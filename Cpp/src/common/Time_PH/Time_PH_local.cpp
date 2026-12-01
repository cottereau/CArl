#include "Time_PH_entrypoints.h"
#include "common_header_ext_solver_libmesh.h"
#include "PETSC_matrix_operations.h"
#include "Time_PH_common.h"
#include "Time_PH_load.h"
#include "Time_PH_local_state.h"
#include "newmark_kinematic_conversion.h"
#include <petscmat.h>
#include <petscviewer.h>

// One RHS or Newmark state update per local time step. No linear solver here.
// All state vectors are distributed, with the original libMesh DOF numbering.
namespace {
using namespace carl::time_ph;

struct State {
    Vec u,v,a;
    MPI_Comm comm;
    explicit State(Vec layout) : u(NULL),v(NULL),a(NULL),comm(PetscObjectComm((PetscObject)layout)) {
        CHKERRABORT(comm, VecDuplicate(layout,&u));
        CHKERRABORT(comm, VecDuplicate(layout,&v));
        CHKERRABORT(comm, VecDuplicate(layout,&a));
        zero();
    }
    ~State() { VecDestroy(&u); VecDestroy(&v); VecDestroy(&a); }
    State(const State&) = delete;
    State& operator=(const State&) = delete;
    void zero() { CHKERRABORT(comm,VecSet(u,0.)); CHKERRABORT(comm,VecSet(v,0.)); CHKERRABORT(comm,VecSet(a,0.)); }
    void copy(const State& s) { CHKERRABORT(comm,VecCopy(s.u,u)); CHKERRABORT(comm,VecCopy(s.v,v)); CHKERRABORT(comm,VecCopy(s.a,a)); }
    void add(double sign,const State& s) { CHKERRABORT(comm,VecAXPY(u,sign,s.u)); CHKERRABORT(comm,VecAXPY(v,sign,s.v)); CHKERRABORT(comm,VecAXPY(a,sign,s.a)); }
    void load(const std::string& base);
    void save(const std::string& base,int rank) const;
};

void load_vec(Vec v,const std::string& path) {
    MPI_Comm comm=PetscObjectComm((PetscObject)v); PetscViewer viewer;
    CHKERRABORT(comm,PetscViewerBinaryOpen(comm,path.c_str(),FILE_MODE_READ,&viewer));
    CHKERRABORT(comm,VecLoad(v,viewer));
    CHKERRABORT(comm,PetscViewerDestroy(&viewer));
}
void save_vec(Vec v,const std::string& path,int rank) {
    MPI_Comm comm=PetscObjectComm((PetscObject)v); PetscViewer viewer;
    CHKERRABORT(comm,PetscViewerBinaryOpen(comm,path.c_str(),FILE_MODE_WRITE,&viewer));
    CHKERRABORT(comm,VecView(v,viewer));
    CHKERRABORT(comm,PetscViewerDestroy(&viewer));
    // Same binary format and block size as carl::write_PETSC_vector.
    if(rank==0) { std::ofstream out((path+".info").c_str()); out<<"-vecload_block_size 1\n"; check_stream(out,path+".info"); }
}
void State::load(const std::string& base) {
    load_vec(u,base+"_disp.petscvec"); load_vec(v,base+"_vel.petscvec"); load_vec(a,base+"_acc.petscvec");
}
void State::save(const std::string& base,int rank) const {
    save_vec(u,base+"_disp.petscvec",rank); save_vec(v,base+"_vel.petscvec",rank); save_vec(a,base+"_acc.petscvec",rank);
}
Mat load_mat(MPI_Comm comm,const std::string& path,PetscInt nr,PetscInt nc,PetscInt gr,PetscInt gc) {
    Mat A; PetscViewer viewer;
    CHKERRABORT(comm,MatCreate(comm,&A));
    if(gr!=PETSC_DECIDE) CHKERRABORT(comm,MatSetSizes(A,nr,nc,gr,gc));
    CHKERRABORT(comm,MatSetType(A,MATAIJ));
    CHKERRABORT(comm,PetscViewerBinaryOpen(comm,path.c_str(),FILE_MODE_READ,&viewer));
    CHKERRABORT(comm,MatLoad(A,viewer));
    CHKERRABORT(comm,PetscViewerDestroy(&viewer));
    return A;
}

// Assemble K_eff u_{j} = f_j + Newmark history; no solution is computed here.
void assemble_newmark_rhs(Mat M,Mat D,Vec force,const State& old,
                          Vec uhat,Vec vhat,Vec rhs,Vec tmp,
                          const carl::newmark_kinematic_parameters& p) {
    MPI_Comm comm=old.comm;
    const double h=p.delta_t,b=p.alpha,g=p.delta;
    const double a0=1./(b*h*h), a1=g/(b*h);
    CHKERRABORT(comm,VecCopy(old.u,uhat));
    CHKERRABORT(comm,VecAXPY(uhat,h,old.v));
    CHKERRABORT(comm,VecAXPY(uhat,h*h*(.5-b),old.a));
    CHKERRABORT(comm,VecCopy(old.v,vhat));
    CHKERRABORT(comm,VecAXPY(vhat,h*(1.-g),old.a));
    CHKERRABORT(comm,VecCopy(force,rhs));
    CHKERRABORT(comm,MatMult(M,uhat,tmp));
    CHKERRABORT(comm,VecAXPY(rhs,a0,tmp));
    CHKERRABORT(comm,MatMult(D,uhat,tmp));
    CHKERRABORT(comm,VecAXPY(rhs,a1,tmp));
    CHKERRABORT(comm,MatMult(D,vhat,tmp));
    CHKERRABORT(comm,VecAXPY(rhs,-1.,tmp));
}
// Integrate the displacement returned by the generic linear solver.
void update_newmark_state(const State& old,State& next,Vec uhat,
                          const carl::newmark_kinematic_parameters& p) {
    MPI_Comm comm=old.comm;
    const double h=p.delta_t,b=p.alpha, a0=1./(b*h*h);
    CHKERRABORT(comm,VecCopy(old.u,uhat));
    CHKERRABORT(comm,VecAXPY(uhat,h,old.v));
    CHKERRABORT(comm,VecAXPY(uhat,h*h*(.5-b),old.a));
    CHKERRABORT(comm,VecCopy(next.u,next.a));
    CHKERRABORT(comm,VecAXPY(next.a,-1.,uhat));
    CHKERRABORT(comm,VecScale(next.a,a0));
    CHKERRABORT(comm,VecCopy(next.u,next.v));
    carl::displacement_to_velocity(next.v,old.u,old.v,old.a,p);
}
} // anonymous namespace

namespace {
enum class LocalStage { RHS, UPDATE };
int run_local_stage(int argc,char** argv,LocalStage stage) {
    libMesh::LibMeshInit init(argc,argv);
    libMesh::Parallel::Communicator& WorldComm=init.comm();
    MPI_Comm comm=WorldComm.get(); const int rank=WorldComm.rank();
    libMesh::PerfLog perf_log("Time_PH local stage");
    GetPot cmd(argc,argv), parser;
    input_file(cmd,parser);
    const std::string domain=required(parser,"Domain"), root=required(parser,"RunFolder");
    const bool is_A=domain=="A";
    homemade_assert_msg(is_A || domain=="B", "Invalid domain");
    const std::string matrices=required(parser,"OutputBaseMatrix");
    const std::string grid_file=required(parser,"TimeDiscretization");
    const std::string newmark_file=required(parser,"NewmarkParameters");
    const TimeGrid grid=read_grid(grid_file);
    check_newmark(newmark_file);
    const unsigned int substeps=std::stoul(required(parser,"Substeps"));
    const std::string role=required(parser,"TimeRole");
    homemade_assert_msg(role=="MACRO" || role=="MICRO","Invalid PH time role");
    const bool is_micro=role=="MICRO";
    homemade_assert_msg(is_micro || substeps==1,"A time-macro domain takes one step");
    const LocalTimeState local=read_local_time_state(root,domain,role,substeps,grid.n,stage==LocalStage::UPDATE);
    const unsigned int step=local.step;
    const std::string mode=local.mode, folder=step_folder(root,step);
    const double sign=is_A ? -1. : 1.; // FETI convention; independent of time roles.
    const std::string boundary=required(parser,"BoundaryType");
    homemade_assert_msg(boundary=="CLAMPED_Z0" || boundary=="PRESCRIBED_Z5" || boundary=="NONE" || boundary=="TRACTION_Z0", "Unknown PH boundary type");
    const double penalty=std::stod(optional(parser,"Penalty","1e10"));
    const double amplitude=std::stod(optional(parser,"Amplitude","1"));
    const double omega=std::stod(optional(parser,"Omega","17500"));
    const double cycles=std::stod(optional(parser,"ExcitationCycles","1"));
    homemade_assert_msg(std::isfinite(penalty) && penalty>=0. && std::isfinite(amplitude) &&
        std::isfinite(omega) && omega>=0. && std::isfinite(cycles) && cycles>=0., "Invalid loading parameters");
    carl::newmark_kinematic_parameters p;
    carl::read_newmark_kinematic_parameters(grid_file,newmark_file,p);

    // Vector ownership is established using the assembled load shape. All files
    // use the same global DOF ordering, independent of the rank count.
    Vec layout;
    CHKERRABORT(comm,VecCreate(comm,&layout));
    CHKERRABORT(comm,VecSetFromOptions(layout));
    load_vec(layout,matrices+"_load_shape.petscvec");
    {
        if(mode=="RECONSTRUCT") {
            State free_state(layout),linked(layout),corrected(layout);
            for(unsigned int j=1;j<=substeps;++j) {
                const unsigned int index=(step-1)*substeps+j;
                free_state.load(folder+"/free_"+domain+"_"+std::to_string(j));
                linked.load(folder+"/linked_final_"+domain+"_"+std::to_string(j));
                corrected.copy(free_state); corrected.add(sign,linked);
                const std::string base=folder+"/result_coupled_solution_"+domain+"_"+std::to_string(index);
                save_vec(corrected.u,base+".petscvec",rank);
                if(j==substeps) corrected.save(folder+"/accepted_"+domain,rank);
            }
        } else {
            const unsigned int j=local.substep;
            homemade_assert_msg(j>=1 && j<=substeps,"Invalid local substep");
            const std::string trajectory=folder+(mode=="FREE"?"/free_":mode=="CORRECT"?"/linked_final_":"/linked_work_")+domain+"_";
            const std::string work=folder+"/local_"+domain;
            State old(layout),next(layout);
            if(j>1) old.load(trajectory+std::to_string(j-1));
            else if(mode=="FREE") old.load(step==1 ? required(parser,"OutputBaseInitCond") : step_folder(root,step-1)+"/accepted_"+domain);
            // Otherwise j=1 starts from a ZERO linked state on EVERY CG action
            // and on the final corrector. Never read the previous iteration.
            Vec uhat; CHKERRABORT(comm,VecDuplicate(layout,&uhat));
            if(stage==LocalStage::RHS) {
                Vec force,link,vhat,rhs,tmp;
                for(Vec* v:{&force,&link,&vhat,&rhs,&tmp}) CHKERRABORT(comm,VecDuplicate(layout,v));
                const double alpha=static_cast<double>(j)/substeps;
                if(mode=="FREE") {
                    const unsigned int index=(step-1)*substeps+j;
                    const double t=grid.t0+index*grid.dt;
                    CHKERRABORT(comm,VecCopy(layout,force));
                    const double imposed=load_amplitude(boundary,t,amplitude,omega,cycles);
                    CHKERRABORT(comm,VecScale(force,imposed));
                    if(is_micro && step>1) {
                        load_vec(link,step_folder(root,step-1)+"/ext_solver_"+domain+"_rhs.petscvec");
                        CHKERRABORT(comm,VecAXPY(force,sign*(1.-alpha),link));
                    }
                } else {
                    load_vec(force,folder+"/ext_solver_"+domain+"_rhs.petscvec");
                    CHKERRABORT(comm,VecScale(force,alpha));
                }
                PetscInt n,nl;
                CHKERRABORT(comm,VecGetSize(layout,&n)); CHKERRABORT(comm,VecGetLocalSize(layout,&nl));
                Mat M=load_mat(comm,matrices+"_M_sys_mat.petscmat",nl,nl,n,n);
                Mat D=load_mat(comm,matrices+"_C_sys_mat.petscmat",nl,nl,n,n);
                assemble_newmark_rhs(M,D,force,old,uhat,vhat,rhs,tmp,p);
                save_vec(rhs,work+"_rhs.petscvec",rank);
                MatDestroy(&M); MatDestroy(&D);
                for(Vec* v:{&force,&link,&vhat,&rhs,&tmp}) VecDestroy(v);
            } else {
                load_vec(next.u,work+"_sys_sol_vec.petscvec");
                update_newmark_state(old,next,uhat,p);
                next.save(trajectory+std::to_string(j),rank);
                if(j==substeps) {
                    const std::string output=folder+(mode=="FREE"?"/ext_solver_u0_":"/ext_solver_")+domain+"_sys_sol_vec.petscvec";
                    save_vec(next.v,output,rank); // FETI receives terminal VELOCITY.
                }
            }
            VecDestroy(&uhat);
        }
    }
    VecDestroy(&layout);
    return 0;
}
} // anonymous namespace
int carl::time_ph::assemble_rhs(int argc,char** argv) { return run_local_stage(argc,argv,LocalStage::RHS); }
int carl::time_ph::update_init_cond(int argc,char** argv) { return run_local_stage(argc,argv,LocalStage::UPDATE); }
