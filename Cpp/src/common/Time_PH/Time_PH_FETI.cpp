#include "Time_PH_entrypoints.h"
#include "Time_PH_common.h"
#include "FETI_operations.h"

// Thin PH adapter around the ORIGINAL FETI_Operations. The two velocity
// responses read from disk have already been time-integrated by each solver.
// The original static branch is selected without --time-ph.
namespace carl {
namespace time_ph {
class Interface : public FETI_Operations {
public:
    Interface(libMesh::Parallel::Communicator& comm,const std::string& scratch,
              const std::string& coupling) : FETI_Operations(comm,scratch,coupling) {}

    void init_matrices() {
        using_rb_modes(false);
        set_coupling_matrix_R_micro(); set_coupling_matrix_R_BIG();
        homemade_assert_msg(m_C_R_micro_M==m_C_R_BIG_M && m_C_R_micro_M_local==m_C_R_BIG_M_local,
                            "Incompatible interface row layouts");
    }
    void configure_pc(BaseCGPrecondType pc,bool initial) {
        // The original Jacobi reload path sets the matrix-present flag without
        // loading the mediator matrix. Rebuild the inexpensive diagonal instead.
        set_preconditioner(pc,initial || pc==BaseCGPrecondType::COUPLING_JACOBI);
        if(pc==BaseCGPrecondType::COUPLING_OPERATOR) {
            // Accurate application of the usual mediator preconditioner.
            CHKERRABORT(m_comm.get(),KSPSetTolerances(m_coupling_precond_solver,1.e-12,1.e-50,PETSC_DEFAULT,10000));
            CHKERRABORT(m_comm.get(),KSPSetInitialGuessNonzero(m_coupling_precond_solver,PETSC_FALSE));
        }
        if(pc==BaseCGPrecondType::COUPLING_JACOBI) {
            PetscReal minval;
            CHKERRABORT(m_comm.get(),VecMin(m_coupling_jacobi_precond_vec,NULL,&minval));
            homemade_assert_msg(std::isfinite(minval) && minval>0.,"Invalid mediator diagonal");
        }
    }
    void check_pc() {
        if(m_precond_type==BaseCGPrecondType::COUPLING_OPERATOR) {
            KSPConvergedReason reason;
            CHKERRABORT(m_comm.get(),KSPGetConvergedReason(m_coupling_precond_solver,&reason));
            homemade_assert_msg(reason>0,"Mediator preconditioner failed");
        }
    }
    double residual_norm() const {
        PetscReal norm;
        CHKERRABORT(m_comm.get(),VecNorm(m_current_residual,NORM_2,&norm));
        return norm;
    }
    void write_status(const char* status) {
        if(m_comm.rank()==0) {
            const std::string path=m_scratch_folder_path+"/PH_interface_status.dat";
            std::ofstream out(path.c_str()); out<<status<<'\n'; check_stream(out,path);
        }
    }
    void setup_init() { initialize_phi_0(); export_phi(); }
    void load_current_phi() {
        initialize_phi_0();
        read_PETSC_vector(m_current_phi,m_scratch_folder_path+"/FETI_iter__phi__current.petscvec",m_comm.get());
    }
    void setup_finish(double abs_norm) {
        // setup_init has already written the zero multiplier. No rigid body modes.
        load_current_phi();
        read_decoupled_solutions(); calculate_initial_r();
        const double norm=residual_norm();
        homemade_assert_msg(std::isfinite(norm),"Nonfinite initial interface residual");
        if(m_comm.rank()==0) {
            const std::string path=m_scratch_folder_path+"/PH_initial_residual.dat";
            std::ofstream out(path.c_str()); out<<std::setprecision(17)<<norm<<'\n'; check_stream(out,path);
        }
        calculate_initial_p(); check_pc();
        export_inital_vecs(); export_initial_scalar_data();
        if(norm<=abs_norm) {
            // Exact zero (or prescribed absolute tolerance) is convergence, not a CG breakdown.
            write_status("CONVERGED");
        } else {
            PetscScalar rho;
            CHKERRABORT(m_comm.get(),VecDot(m_current_residual,m_current_z,&rho));
            homemade_assert_msg(std::isfinite(PetscRealPart(rho)) && PetscRealPart(rho)>0.,"Nonpositive initial FETI rho");
            export_ext_solver_rhs_initial(); write_status("ITERATING");
        }
    }
    void iterate(double rel,double abs_rho,double divergence,int maxiter,double abs_norm,double rel_norm) {
        read_scalar_data(); read_vector_data(); read_ext_solver_output();
        homemade_assert_msg(m_kkk>=0 && m_kkk<maxiter && std::isfinite(m_previous_rho) && m_previous_rho>0.,"Invalid previous FETI iteration");
        calculate_q();
        PetscScalar curvature;
        CHKERRABORT(m_comm.get(),VecDot(m_previous_p_ptr[m_kkk],m_previous_q_ptr[m_kkk],&curvature));
        homemade_assert_msg(std::isfinite(PetscRealPart(curvature)) && PetscRealPart(curvature)>0.,
                            "Nonpositive p.H_PH.p: stop before CG division");
        calculate_phi(); calculate_r(); calculate_z(); check_pc();
        calculate_scalar_data();
        double initial_norm=0.;
        std::ifstream initial((m_scratch_folder_path+"/PH_initial_residual.dat").c_str());
        homemade_assert_msg((initial>>initial_norm) && std::isfinite(initial_norm),"Invalid initial norm file");
        const double norm=residual_norm();
        homemade_assert_msg(std::isfinite(norm) && std::isfinite(m_current_rho) && m_current_rho>=0.,"Nonfinite or negative FETI residual");
        const bool converged=norm<=abs_norm ||
            ((m_current_rho<=abs_rho || m_current_rho<=rel*m_rho_0) && norm<=abs_norm+rel_norm*initial_norm);
        export_scalar_data(); export_r(); export_phi(); export_q();
        if(m_comm.rank()==0) std::cout<<"PH FETI iteration "<<m_kkk+1<<", ||r|| = "<<norm<<", rho = "<<m_current_rho<<std::endl;
        if(converged) {
            write_status("CONVERGED");
        } else {
            homemade_assert_msg(m_current_rho>0. && m_current_rho<=divergence*m_rho_0 && m_kkk+1<maxiter,"PH FETI did not converge");
            calculate_p(); export_p(); export_ext_solver_rhs_Ct_p(); write_status("ITERATING");
        }
    }
    void solution() {
        std::ifstream in((m_scratch_folder_path+"/PH_interface_status.dat").c_str());
        std::string status;
        homemade_assert_msg((in>>status) && status=="CONVERGED","PH solution requires a converged interface");
        load_current_phi();
        export_ext_solver_rhs_Ct_phi();
    }
    // Independent check using the *actual corrected states*, not the CG recurrence.
    void verify(double abs_norm,double rel_norm) {
        Vec a,b,ta,tb;
        CHKERRABORT(m_comm.get(),MatCreateVecs(m_C_R_BIG,&a,&ta));
        CHKERRABORT(m_comm.get(),MatCreateVecs(m_C_R_micro,&b,&tb));
        read_PETSC_vector(a,m_scratch_folder_path+"/accepted_A_vel.petscvec",m_comm.get());
        read_PETSC_vector(b,m_scratch_folder_path+"/accepted_B_vel.petscvec",m_comm.get());
        CHKERRABORT(m_comm.get(),MatMult(m_C_R_BIG,a,ta));
        CHKERRABORT(m_comm.get(),MatMult(m_C_R_micro,b,tb));
        PetscReal na,nb,nr;
        CHKERRABORT(m_comm.get(),VecNorm(ta,NORM_2,&na));
        CHKERRABORT(m_comm.get(),VecNorm(tb,NORM_2,&nb));
        CHKERRABORT(m_comm.get(),VecAXPY(ta,-1.,tb));
        CHKERRABORT(m_comm.get(),VecNorm(ta,NORM_2,&nr));
        double initial_norm;
        std::ifstream in((m_scratch_folder_path+"/PH_initial_residual.dat").c_str());
        homemade_assert_msg((in>>initial_norm) && std::isfinite(initial_norm),"Missing initial residual norm");
        const double scale=std::max(initial_norm,std::max((double)na,(double)nb));
        const double bound=abs_norm+rel_norm*scale;
        if(m_comm.rank()==0) {
            const std::string path=m_scratch_folder_path+"/PH_velocity_jump.dat";
            std::ofstream out(path.c_str()); out<<std::setprecision(17)<<nr<<' '<<na<<' '<<nb<<' '<<initial_norm<<' '<<bound<<'\n'; check_stream(out,path);
            std::cout<<"PH terminal velocity jump "<<nr<<" (bound "<<bound<<")"<<std::endl;
        }
        VecDestroy(&a); VecDestroy(&b); VecDestroy(&ta); VecDestroy(&tb);
        homemade_assert_msg(std::isfinite(nr) && std::isfinite(bound) && nr<=bound,"Corrected velocity jump exceeds tolerance; macro step NOT accepted");
    }
};
} // namespace time_ph
} // namespace carl

namespace {
enum class Stage { SETUP_INIT, SETUP_FINISH, ITERATE, SOLUTION, VERIFY };
int run_feti_stage(int argc,char** argv,Stage stage) {
    using namespace carl::time_ph;
    libMesh::LibMeshInit init(argc,argv);
    // Existing FETI routines do not check every PETSc return code. Fail the PH job
    // immediately on PETSc errors rather than publishing partially read vectors.
    CHKERRABORT(init.comm().get(),PetscPushErrorHandler(PetscAbortErrorHandler,NULL));
    libMesh::PerfLog perf_log("Time_PH FETI interface");
    GetPot cmd(argc,argv),parser; input_file(cmd,parser);
    const int step=std::stoi(required(cmd,"--step"));
    const unsigned int macro_steps=std::stoul(required(parser,"MacroSteps"));
    homemade_assert_msg(step>0 && static_cast<unsigned int>(step)<=macro_steps,"Invalid macro step");
    const std::string root=required(parser,"RunFolder"), coupling=required(parser,"CouplingMatricesFolder");
    const std::string pc=optional(parser,"CGPreconditionerType","Coupling_operator_jacobi");
    homemade_assert_msg(pc=="Coupling_operator" || pc=="Coupling_operator_jacobi","PH requires a positive mediator preconditioner");
    const double rel=std::stod(optional(parser,"CoupledConvRel","1e-12"));
    const double abs_rho=std::stod(optional(parser,"CoupledConvAbs","1e-24"));
    const double div=std::stod(optional(parser,"CoupledDiv","1e5"));
    const int maxiter=std::stoi(optional(parser,"CoupledIterMax","1000"));
    const double rel_norm=std::stod(optional(parser,"InterfaceCheckRel","1e-6"));
    const double abs_norm=std::stod(optional(parser,"InterfaceCheckAbs","1e-12"));
    homemade_assert_msg(std::isfinite(rel) && rel>0. && rel<1. && std::isfinite(abs_rho) && abs_rho>=0. &&
        std::isfinite(div) && div>1. && maxiter>0 && std::isfinite(rel_norm) && rel_norm>0. && rel_norm<1. &&
        std::isfinite(abs_norm) && abs_norm>=0.,"Invalid PH convergence tolerances");
    Interface feti(init.comm(),step_folder(root,step),coupling);
    feti.init_matrices();
    if(stage==Stage::SETUP_INIT) feti.setup_init();
    else if(stage==Stage::SOLUTION) feti.solution();
    else if(stage==Stage::VERIFY) feti.verify(abs_norm,rel_norm);
    else {
        feti.configure_pc(pc=="Coupling_operator"?carl::BaseCGPrecondType::COUPLING_OPERATOR:carl::BaseCGPrecondType::COUPLING_JACOBI,stage==Stage::SETUP_FINISH);
        if(stage==Stage::SETUP_FINISH) feti.setup_finish(abs_norm);
        else feti.iterate(rel,abs_rho,div,maxiter,abs_norm,rel_norm);
    }
    return 0;
}
} // anonymous namespace
int carl::time_ph::feti_setup_init(int argc,char** argv) { return run_feti_stage(argc,argv,Stage::SETUP_INIT); }
int carl::time_ph::feti_setup_finish(int argc,char** argv) { return run_feti_stage(argc,argv,Stage::SETUP_FINISH); }
int carl::time_ph::feti_iterate(int argc,char** argv) { return run_feti_stage(argc,argv,Stage::ITERATE); }
int carl::time_ph::feti_solution(int argc,char** argv) { return run_feti_stage(argc,argv,Stage::SOLUTION); }
int carl::time_ph::iterate_finish(int argc,char** argv) { return run_feti_stage(argc,argv,Stage::VERIFY); }
