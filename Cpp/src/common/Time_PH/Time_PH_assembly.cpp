#include "Time_PH_entrypoints.h"
#include "libmesh_init_dyn_lin_homogeneous.h"
#include "Time_PH_common.h"
#include "newmark_kinematic_conversion.h"
#include <petscsys.h>
#include "libmesh/fe_base.h"
#include "libmesh/quadrature_gauss.h"
#include "libmesh/dof_map.h"
#include "Time_PH_load.h"
#include <array>
#include <algorithm>

// The same spatial assembly as Time_Mono, with the actual PH time step.
// A single assembly rank preserves the DOF numbering of the original coupling assembler.
namespace {
// Export the actual libMesh Dynamic DOF numbers, not Gmsh node numbers.
// Restricted to affine, axis-aligned Q1 HEX8, as required by the box assembler.
void export_box_map(const libMesh::Mesh& mesh,const libMesh::NewmarkSystem& sys,const std::string& path) {
    using carl::time_ph::check_stream;
    std::ofstream f(path.c_str());
    f<<std::setprecision(17)<<"CARL_BOX_MAP_V1 "<<sys.n_dofs()<<' '<<mesh.n_active_elem()<<'\n';
    for(auto it=mesh.active_local_elements_begin();it!=mesh.active_local_elements_end();++it) {
        const libMesh::Elem* e=*it;
        homemade_assert_msg(e->type()==libMesh::HEX8,"Box map requires HEX8 elements");
        std::array<double,3> lo,hi;
        for(int d=0;d<3;++d) lo[d]=hi[d]=e->point(0)(d);
        for(unsigned i=0;i<8;++i) for(int d=0;d<3;++d) {
            lo[d]=std::min(lo[d],e->point(i)(d)); hi[d]=std::max(hi[d],e->point(i)(d));
        }
        std::array<const libMesh::Node*,8> corners={{nullptr,nullptr,nullptr,nullptr,nullptr,nullptr,nullptr,nullptr}};
        for(unsigned i=0;i<8;++i) {
            const libMesh::Node* n=e->node_ptr(i);int k=0;
            for(int d=0;d<3;++d) {
                homemade_assert_msg(hi[d]-lo[d]>1.e-9,"Degenerate box");
                if(std::abs((*n)(d)-hi[d])<1.e-10) k|=1<<d;
                else homemade_assert_msg(std::abs((*n)(d)-lo[d])<1.e-10,"Not an axis-aligned box");
            }
            homemade_assert_msg(corners[k]==nullptr,"Duplicate box corner");corners[k]=n;
        }
        f<<1;for(int d=0;d<3;++d) f<<' '<<lo[d]<<' '<<hi[d];f<<'\n';
        for(const auto* n:corners) {
            homemade_assert_msg(n!=nullptr,"Missing box corner");
            f<<n->dof_number(sys.number(),0,0)<<' '<<n->dof_number(sys.number(),1,0)<<' '<<n->dof_number(sys.number(),2,0)<<'\n';
        }
    }
    f.close();check_stream(f,path);
}
void apply_initial(libMesh::EquationSystems& es, const std::string& name) {
    libMesh::NewmarkSystem& sys = es.get_system<libMesh::NewmarkSystem>(name);
    sys.get_vector("displacement").zero();
    sys.get_vector("velocity").zero();
    sys.get_vector("acceleration").zero();
}
}
int carl::time_ph::assemble(int argc, char** argv) {
    using namespace carl::time_ph;
    libMesh::LibMeshInit init(argc,argv);
    libMesh::Parallel::Communicator& WorldComm=init.comm();
    homemade_assert_msg(WorldComm.size()==1,"PH assembly uses one rank, as the coupling assembly");
    MPI_Comm comm=WorldComm.get();
    CHKERRABORT(comm,PetscPushErrorHandler(PetscAbortErrorHandler,NULL));
    libMesh::PerfLog perf_log("Time_PH assembly");
    GetPot cmd(argc,argv), parser; input_file(cmd,parser);
    libmesh_init_dyn_input_params input_params;
    get_input_params(parser,input_params);
    const TimeGrid grid=read_grid(input_params.time_discretization_file);
    check_newmark(input_params.newmark_params_file);
    const std::string role=required(parser,"TimeRole");
    homemade_assert_msg(role=="MACRO" || role=="MICRO","Invalid time role");
    carl::newmark_kinematic_parameters p;
    carl::read_newmark_kinematic_parameters(input_params.time_discretization_file,input_params.newmark_params_file,p);
    const std::string boundary=required(parser,"BoundaryType");
    const double penalty=std::stod(optional(parser,"Penalty","1e10"));
    homemade_assert_msg(boundary=="CLAMPED_Z0" || boundary=="PRESCRIBED_Z5" || boundary=="NONE" || boundary=="TRACTION_Z0","Unknown PH boundary type");
    homemade_assert_msg(std::isfinite(penalty) && ((boundary=="NONE" || boundary=="TRACTION_Z0") ? penalty>=0. : penalty>0.),"Invalid penalty");
    libmesh_example_requires(3 == LIBMESH_DIM,"3D support");
    perf_log.push("Meshes");
    libMesh::Mesh system_mesh(WorldComm,3), mesh_weight(WorldComm,3);
    system_mesh.read(input_params.mesh_file); system_mesh.prepare_for_use();
    mesh_weight.allow_renumbering(false);
    mesh_weight.read(input_params.mesh_weight_file); mesh_weight.prepare_for_use();
    perf_log.pop("Meshes");
    libMesh::EquationSystems equation_systems(system_mesh);
    libMesh::NewmarkSystem& sys=add_dynamic(equation_systems);
    sys.attach_init_function(apply_initial);
    equation_systems.init();
    sys.time=grid.t0;
    sys.set_newmark_parameters(p.delta_t,p.alpha,p.delta);
    set_homogeneous_physical_properties(equation_systems,input_params.physical_params_file);
    weight_parameter_function system_weight(mesh_weight);
    system_weight.set_parameters(input_params.weight_domain_idx_file);
    perf_log.push("Assembly");
    assemble_matrices_dynamic_with_weight(equation_systems,"Dynamic",system_weight,input_params.system_type);
    sys.compute_matrix();
    sys.matrix->close();
    auto* u=libMesh::cast_ptr<libMesh::PetscVector<libMesh::Number>*>(&sys.get_vector("displacement"));
    auto* v=libMesh::cast_ptr<libMesh::PetscVector<libMesh::Number>*>(&sys.get_vector("velocity"));
    auto* a=libMesh::cast_ptr<libMesh::PetscVector<libMesh::Number>*>(&sys.get_vector("acceleration"));
    Vec load_shape;
    CHKERRABORT(comm,VecDuplicate(u->vec(),&load_shape));
    CHKERRABORT(comm,VecSet(load_shape,0.));
    unsigned int count=0;
    // Preserve the original Barre_traction geometric BCs. No matrix subtraction.
    for(auto it=system_mesh.local_nodes_begin(); it!=system_mesh.local_nodes_end(); ++it) {
        const libMesh::Node* node=*it;
        const bool clamp=boundary=="CLAMPED_Z0" && std::abs((*node)(2))<1.e-6;
        const bool prescribed=boundary=="PRESCRIBED_Z5" && std::abs((*node)(2)-5.)<1.e-6;
        if(!clamp && !prescribed) continue;
        for(unsigned int var=(clamp?0:2); var<3; ++var) {
            const PetscInt dof=node->dof_number(sys.number(),var,0);
            sys.matrix->add(dof,dof,penalty);
            if(prescribed) CHKERRABORT(comm,VecSetValue(load_shape,dof,penalty,INSERT_VALUES));
            ++count;
        }
    }
    // A unit total force in +z, distributed consistently over z=0.
    // This face is outside the overlap in Barre_libre (alpha_A=1).
    double area=0.;
    if(boundary=="TRACTION_Z0") {
        const libMesh::DofMap& dm=sys.get_dof_map();
        const libMesh::FEType ft=dm.variable_type(2);
        libMesh::UniquePtr<libMesh::FEBase> face(libMesh::FEBase::build(3,ft));
        libMesh::QGauss qface(2,ft.default_quadrature_order());
        face->attach_quadrature_rule(&qface);
        const auto& JxW=face->get_JxW();
        const auto& phi=face->get_phi();
        const auto& xyz=face->get_xyz();
        std::vector<libMesh::dof_id_type> dofs;
        for(auto it=system_mesh.active_local_elements_begin(); it!=system_mesh.active_local_elements_end(); ++it) {
            const libMesh::Elem* e=*it;
            dm.dof_indices(e,dofs,2);
            for(unsigned int side=0;side<e->n_sides();++side) {
                if(e->neighbor_ptr(side)!=nullptr) continue;
                face->reinit(e,side);
                bool on_z0=!xyz.empty();
                for(const auto& x:xyz) on_z0=on_z0 && std::abs(x(2))<1.e-8;
                if(!on_z0) continue;
                homemade_assert_msg(phi.size()==dofs.size(),"Unexpected traction basis size");
                for(unsigned int q=0;q<JxW.size();++q) {
                    area+=JxW[q];
                    for(unsigned int i=0;i<dofs.size();++i)
                        CHKERRABORT(comm,VecSetValue(load_shape,dofs[i],JxW[q]*phi[i][q],ADD_VALUES));
                }
            }
        }
        homemade_assert_msg(std::isfinite(area) && area>0.,"No traction face found at z=0");
    }
    homemade_assert_msg(boundary=="NONE" || boundary=="TRACTION_Z0" || count>0,"No DOFs found for PH boundary condition");
    sys.matrix->close();
    CHKERRABORT(comm,VecAssemblyBegin(load_shape));
    CHKERRABORT(comm,VecAssemblyEnd(load_shape));
    if(boundary=="TRACTION_Z0") {
        CHKERRABORT(comm,VecScale(load_shape,1./area));
        PetscScalar resultant;
        CHKERRABORT(comm,VecSum(load_shape,&resultant));
        homemade_assert_msg(std::abs(PetscRealPart(resultant)-1.)<1.e-10,"Unit traction resultant mismatch");
        std::cout<<"PH traction at z=0: area="<<area<<", unit resultant="<<resultant<<std::endl;
    }
    const std::string base=input_params.output_base_matrix, initial=input_params.output_base_init_cond;
    const std::string export_map=optional(parser,"ExportBoxMap","NO");
    homemade_assert_msg(export_map=="YES" || export_map=="NO","ExportBoxMap must be YES or NO");
    if(export_map=="YES") export_box_map(system_mesh,sys,base+"_box.map");
    carl::write_PETSC_vector(*u,initial+"_disp.petscvec");
    carl::write_PETSC_vector(*v,initial+"_vel.petscvec");
    carl::write_PETSC_vector(*a,initial+"_acc.petscvec");
    carl::write_PETSC_matrix(*libMesh::cast_ptr<libMesh::PetscMatrix<libMesh::Number>*>(sys.matrix),base+"_sys_mat.petscmat");
    carl::write_PETSC_matrix(*libMesh::cast_ptr<libMesh::PetscMatrix<libMesh::Number>*>(&sys.get_matrix("mass")),base+"_M_sys_mat.petscmat");
    carl::write_PETSC_matrix(*libMesh::cast_ptr<libMesh::PetscMatrix<libMesh::Number>*>(&sys.get_matrix("stiffness")),base+"_K_sys_mat.petscmat");
    carl::write_PETSC_matrix(*libMesh::cast_ptr<libMesh::PetscMatrix<libMesh::Number>*>(&sys.get_matrix("damping")),base+"_C_sys_mat.petscmat");
    carl::write_PETSC_vector(load_shape,base+"_load_shape.petscvec",0,comm);
    VecDestroy(&load_shape);
    perf_log.pop("Assembly");
    std::cout<<"PH "<<required(parser,"Domain")<<": "<<role<<", dt="<<grid.dt<<", penalized DOFs="<<count<<std::endl;
    return 0;
}
