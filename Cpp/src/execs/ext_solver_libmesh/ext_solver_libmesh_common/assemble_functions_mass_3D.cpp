#include "assemble_functions_elasticity_3D.h"
#include "assemble_functions_mass_3D.h"
#include "PETSC_matrix_operations.h"

using namespace libMesh;


// CArl-SSI: row-sum mass lumping.  SEM3D's mass is diagonal by construction (GLL
// collocation) and it integrates explicitly; the libMesh stand-in for it gets the
// same structure by lumping each element's mass before Mtilde = M + beta dt^2 K +
// gamma dt C is formed.  With beta = 0 and C = 0, Mtilde is then exactly diagonal.
// Row sums of a Q1 hex mass matrix are positive, and they preserve the total
// mass, so sum_ij M_ij (the check in check_band.py) is unchanged by lumping.
static bool s_lump_mass = false;
void set_mass_lumping(bool lump) { s_lump_mass = lump; }

// CArl-SSI: quadrature switch.  Default: QGauss of fe_type.default_quadrature_order()
// (unchanged behaviour).  "Quadrature GaussLobatto": QGaussLobatto of order 2p-1,
// i.e. the p+1 GLL nodes per direction = SEM3D's collocation rule (at p = 1 the
// element nodes: diagonal mass, SEM3D's under-integrated stiffness).
static bool s_quad_gll = false;
void set_quadrature_gll(bool gll) { s_quad_gll = gll; }
bool quadrature_gll() { return s_quad_gll; }
// Point at which the Arlequin weight is looked up.  Gauss points are interior, so
// they are used as is.  GLL points are element corners / faces, i.e. ON the faces
// between mask cells of different alpha (band / soil), where the locator may pick
// either cell; move them 1e-3 of the way to the element's vertex average so the
// lookup is unambiguous (the libMesh locator accepts ~1e-6 outside an element) and
// piecewise-constant alpha is exactly per element, as SEM3D's per-element density.
libMesh::Point carl_alpha_point(const libMesh::Point& qp, const libMesh::Elem* elem)
{
  if (!s_quad_gll) return qp;
  return qp + 1e-3 * (elem->vertex_average() - qp);
}
std::unique_ptr<libMesh::QBase> carl_build_qrule(unsigned int dim, const libMesh::FEType& fe_type)
{
  if (s_quad_gll)
  {
    const int p = static_cast<int>(fe_type.order.get_order());
    return std::unique_ptr<libMesh::QBase>(new libMesh::QGaussLobatto(dim, static_cast<libMesh::Order>(2 * p - 1)));
  }
  return std::unique_ptr<libMesh::QBase>(new libMesh::QGauss(dim, fe_type.default_quadrature_order()));
}

static void lump_rows(libMesh::DenseSubMatrix<libMesh::Number>& SubM, const unsigned int n)
{
  for (unsigned int iii = 0; iii < n; iii++)
  {
    libMesh::Number row = 0;
    for (unsigned int jjj = 0; jjj < n; jjj++) { row += SubM(iii, jjj); SubM(iii, jjj) = 0; }
    SubM(iii, iii) = row;
  }
}

void Update_SubM( libMesh::DenseSubMatrix<libMesh::Number>& SubM,
  unsigned int qp,const std::vector<std::vector<libMesh::Real>> & phi,
  const unsigned int n_components,const unsigned int n_u_dofs,const unsigned int n_v_dofs,
  const std::vector<libMesh::Real>& JxW, double weight)
{
  for (unsigned int iii=0; iii<n_u_dofs; iii++)
  {
    for (unsigned int jjj=0; jjj<n_v_dofs; jjj++)
    {
      SubM(iii,jjj) += weight * JxW[qp]*phi[iii][qp]*phi[jjj][qp];
    }
  }
}



void Update_SubC( libMesh::DenseSubMatrix<libMesh::Number>& SubC,
  libMesh::DenseSubMatrix<libMesh::Number>& SubK,
  libMesh::DenseSubMatrix<libMesh::Number>& SubM,
  const unsigned int n_u_dofs,
  const unsigned int n_v_dofs,
  double CK,double CM)
{
  for (unsigned int iii=0; iii<n_u_dofs; iii++)
  {
    for (unsigned int jjj=0; jjj<n_v_dofs; jjj++)
    {
      SubC(iii,jjj) += CK*SubK(iii,jjj)+CM*SubM(iii,jjj);
    }
  }
}


// Dynamic elasticity with no external forces
void assemble_dynamic_elasticity_with_weight(libMesh::EquationSystems& es,
  const std::string& system_name, weight_parameter_function& weight_mask,
  WeightFunctionSystemType system_type, carl::NewmarkParams* newmark,double CM,double CK)
{

  libmesh_assert_equal_to(system_name, "Dynamic Elasticity");

  libMesh::PerfLog perf_log ("Mass/Stiffness Matrix Assembly ",MASTER_bPerfLog_assemble_fem);

  perf_log.push("Preamble");

  //libMesh::Real deltat = input_params.deltat;
  //libMesh::Real beta = input_params.beta;
  PetscScalar betaDeltat2 = (1-newmark->alpha)*(newmark->beta)*(newmark->deltat)*(newmark->deltat);
  PetscScalar gammaDeltat = (newmark->gamma)*(newmark->deltat);

  const MeshBase & mesh = es.get_mesh();

  const unsigned int dim = mesh.mesh_dimension();

  // - Set up physical properties system ------------------------------------
  libMesh::ExplicitSystem& physical_param_system = es.get_system<libMesh::ExplicitSystem>("PhysicalConstants");
  const unsigned int young_var = physical_param_system.variable_number ("E");
  const unsigned int mu_var = physical_param_system.variable_number ("mu");
  const unsigned int rho_var = physical_param_system.variable_number ("rho");

  const libMesh::DofMap& physical_dof_map = physical_param_system.get_dof_map();
  std::vector<libMesh::dof_id_type> physical_dof_indices_var;

  // The DoF and values of the physical system
  const libMesh::Elem*  phys_elem   = *(mesh.active_local_elements_begin());
  physical_dof_map.dof_indices(phys_elem, physical_dof_indices_var, young_var);
  libMesh::Number localE = physical_param_system.current_solution(physical_dof_indices_var[0]);

  physical_dof_map.dof_indices(phys_elem, physical_dof_indices_var, mu_var);
  libMesh::Number localMu = physical_param_system.current_solution(physical_dof_indices_var[0]);

  physical_dof_map.dof_indices(phys_elem, physical_dof_indices_var, rho_var);
  libMesh::Number localRho = physical_param_system.current_solution(physical_dof_indices_var[0]);

  // - Set up elasticity system ---------------------------------------------
  /* [NEWMARK] */ libMesh::NewmarkSystem& system = es.get_system<libMesh::NewmarkSystem>("Dynamic Elasticity");
  ///* [IMPLICIT]*/ libMesh::LinearImplicitSystem& system = es.get_system<libMesh::LinearImplicitSystem>("Dynamic Elasticity");

  libMesh::SparseMatrix < libMesh::Number > & stiffness = system.get_matrix("stiffness");
  libMesh::SparseMatrix < libMesh::Number > & damping   = system.get_matrix("damping");
  libMesh::SparseMatrix < libMesh::Number > & mass      = system.get_matrix("mass");
  libMesh::NumericVector< libMesh::Number > & force     = system.get_vector("force");
  libMesh::DenseMatrix< libMesh::Number > zero_matrix;
  libMesh::SparseMatrix < libMesh::Number > & mass_tilde = system.add_matrix("mass_tilde");

  const unsigned int n_components = 3;
  const unsigned int u_var = system.variable_number("u");
  const unsigned int v_var = system.variable_number("v");
  const unsigned int w_var = system.variable_number("w");

  const DofMap & dof_map = system.get_dof_map();
  libMesh::FEType fe_type = dof_map.variable_type(u_var);

  // Set up pointers to FEBase's of dimension dim and FE type fe_type
  // -> 3D elements
  std::unique_ptr<libMesh::FEBase> fe (libMesh::FEBase::build(dim, fe_type));
  auto qrule_ptr = carl_build_qrule(dim, fe_type); libMesh::QBase& qrule = *qrule_ptr;
  fe->attach_quadrature_rule (&qrule);

  // -> Faces
  std::unique_ptr<libMesh::FEBase> fe_face (libMesh::FEBase::build(dim, fe_type));
  auto qface_ptr = carl_build_qrule(dim-1, fe_type); libMesh::QBase& qface = *qface_ptr;
  fe_face->attach_quadrature_rule (&qface);

  // Jacobian
  const std::vector<libMesh::Real>& JxW = fe->get_JxW();

  // Shape functions derivatives
  const std::vector<std::vector<libMesh::Real>> & phi = fe->get_phi();
  const std::vector<std::vector<libMesh::RealGradient> >& dphi = fe->get_dphi();

  // Quadrature points
  const std::vector<libMesh::Point>& qp_points = fe->get_xyz();

  // Weights for the Arlequin method
  double weight_alpha = 1;

  libMesh::DenseMatrix<libMesh::Number> Ke;
  libMesh::DenseMatrix<libMesh::Number> Ce;
  libMesh::DenseMatrix<libMesh::Number> Me;
  libMesh::DenseVector<libMesh::Number> Fe;

  libMesh::DenseSubMatrix<libMesh::Number>
  Kuu(Ke), Kuv(Ke), Kuw(Ke),
  Kvu(Ke), Kvv(Ke), Kvw(Ke),
  Kwu(Ke), Kwv(Ke), Kww(Ke);

  libMesh::DenseSubMatrix<libMesh::Number>
  Cuu(Ce), Cuv(Ce), Cuw(Ce),
  Cvu(Ce), Cvv(Ce), Cvw(Ce),
  Cwu(Ce), Cwv(Ce), Cww(Ce);

  libMesh::DenseSubMatrix<libMesh::Number>
  Muu(Me), Muv(Me), Muw(Me),
  Mvu(Me), Mvv(Me), Mvw(Me),
  Mwu(Me), Mwv(Me), Mww(Me);

  libMesh::DenseSubVector<libMesh::Number>
  Fu(Fe),
  Fv(Fe),
  Fw(Fe);

  std::vector<libMesh::dof_id_type> dof_indices;
  std::vector<libMesh::dof_id_type> dof_indices_u;
  std::vector<libMesh::dof_id_type> dof_indices_v;
  std::vector<libMesh::dof_id_type> dof_indices_w;  

  libMesh::MeshBase::const_element_iterator       el     = mesh.active_local_elements_begin();
  const libMesh::MeshBase::const_element_iterator end_el = mesh.active_local_elements_end();

  perf_log.pop("Preamble");

  // For each element
  for ( ; el != end_el; ++el)
  {
    // Get its pointer
    const libMesh::Elem* elem = *el;
    // CArl-SSI: read the material of THIS element.  It used to be read once,
    // from the first local element, which is wrong for a heterogeneous mesh and,
    // in parallel, differs from rank to rank.
    physical_dof_map.dof_indices(elem, physical_dof_indices_var, young_var);
    localE = physical_param_system.current_solution(physical_dof_indices_var[0]);
    physical_dof_map.dof_indices(elem, physical_dof_indices_var, mu_var);
    localMu = physical_param_system.current_solution(physical_dof_indices_var[0]);
    physical_dof_map.dof_indices(elem, physical_dof_indices_var, rho_var);
    localRho = physical_param_system.current_solution(physical_dof_indices_var[0]);

    perf_log.push("Define DoF");
    // The total DoF indices, and those associated to each variable
    
    dof_map.dof_indices (elem, dof_indices);
    dof_map.dof_indices (elem, dof_indices_u, u_var);
    dof_map.dof_indices (elem, dof_indices_v, v_var);
    dof_map.dof_indices (elem, dof_indices_w, w_var);

    const unsigned int n_dofs   = dof_indices.size();
    const unsigned int n_u_dofs = dof_indices_u.size();
    const unsigned int n_v_dofs = dof_indices_v.size();
    const unsigned int n_w_dofs = dof_indices_w.size();

    perf_log.pop("Define DoF");

    // Restart the FE to the "geometry" of the element
    // -> Determines quadrature points, shape functions ...
    // !!! User can change the points to be used (can use other mesh's points
    //    instead of the quadrature points)
    fe->reinit (elem);

    perf_log.push("Matrix manipulations");
    Ke.resize (n_dofs, n_dofs);
    Ce.resize (n_dofs, n_dofs);
    Me.resize (n_dofs, n_dofs);
    Fe.resize (n_dofs);
    //zero_matrix.resize(n_dofs, n_dofs);
    // Set the positions of the sub-matrices
    Kuu.reposition (u_var*n_u_dofs, u_var*n_u_dofs, n_u_dofs, n_u_dofs);
    Kuv.reposition (u_var*n_u_dofs, v_var*n_v_dofs, n_u_dofs, n_v_dofs);
    Kuw.reposition (u_var*n_u_dofs, w_var*n_w_dofs, n_u_dofs, n_w_dofs);

    Kvu.reposition (v_var*n_v_dofs, u_var*n_u_dofs, n_v_dofs, n_u_dofs);
    Kvv.reposition (v_var*n_v_dofs, v_var*n_v_dofs, n_v_dofs, n_v_dofs);
    Kvw.reposition (v_var*n_v_dofs, w_var*n_w_dofs, n_v_dofs, n_w_dofs);

    Kwu.reposition (w_var*n_w_dofs, u_var*n_u_dofs, n_w_dofs, n_u_dofs);
    Kwv.reposition (w_var*n_w_dofs, v_var*n_v_dofs, n_w_dofs, n_v_dofs);
    Kww.reposition (w_var*n_w_dofs, w_var*n_w_dofs, n_w_dofs, n_w_dofs);

    // Set the positions of the sub-matrices
    Cuu.reposition (u_var*n_u_dofs, u_var*n_u_dofs, n_u_dofs, n_u_dofs);
    Cuv.reposition (u_var*n_u_dofs, v_var*n_v_dofs, n_u_dofs, n_v_dofs);
    Cuw.reposition (u_var*n_u_dofs, w_var*n_w_dofs, n_u_dofs, n_w_dofs);

    Cvu.reposition (v_var*n_v_dofs, u_var*n_u_dofs, n_v_dofs, n_u_dofs);
    Cvv.reposition (v_var*n_v_dofs, v_var*n_v_dofs, n_v_dofs, n_v_dofs);
    Cvw.reposition (v_var*n_v_dofs, w_var*n_w_dofs, n_v_dofs, n_w_dofs);

    Cwu.reposition (w_var*n_w_dofs, u_var*n_u_dofs, n_w_dofs, n_u_dofs);
    Cwv.reposition (w_var*n_w_dofs, v_var*n_v_dofs, n_w_dofs, n_v_dofs);
    Cww.reposition (w_var*n_w_dofs, w_var*n_w_dofs, n_w_dofs, n_w_dofs);
    
    // Set the positions of the sub-matrices
    Muu.reposition (u_var*n_u_dofs, u_var*n_u_dofs, n_u_dofs, n_u_dofs);
    Muv.reposition (u_var*n_u_dofs, v_var*n_v_dofs, n_u_dofs, n_v_dofs);
    Muw.reposition (u_var*n_u_dofs, w_var*n_w_dofs, n_u_dofs, n_w_dofs);

    Mvu.reposition (v_var*n_v_dofs, u_var*n_u_dofs, n_v_dofs, n_u_dofs);
    Mvv.reposition (v_var*n_v_dofs, v_var*n_v_dofs, n_v_dofs, n_v_dofs);
    Mvw.reposition (v_var*n_v_dofs, w_var*n_w_dofs, n_v_dofs, n_w_dofs);

    Mwu.reposition (w_var*n_w_dofs, u_var*n_u_dofs, n_w_dofs, n_u_dofs);
    Mwv.reposition (w_var*n_w_dofs, v_var*n_v_dofs, n_w_dofs, n_v_dofs);
    Mww.reposition (w_var*n_w_dofs, w_var*n_w_dofs, n_w_dofs, n_w_dofs);

    Fu.reposition (u_var*n_u_dofs, n_u_dofs);
    Fv.reposition (v_var*n_u_dofs, n_v_dofs);
    Fw.reposition (w_var*n_u_dofs, n_w_dofs);

    perf_log.push("Stiffness/Mass Matrix manipulations");

    // For each quadrature point determinate the sub-matrices elements
    for (unsigned int qp=0; qp<qrule.n_points(); qp++)
    {

      perf_log.push("Element Mass/Stiffness","Matrix element calculations");
      weight_alpha = weight_mask.get_alpha(carl_alpha_point(qp_points[qp], elem),system_type);

      // Internal tension
      Update_SubK_isotropic(Kuu, qp, 0, 0, dphi, n_components, n_u_dofs, JxW, localE, localMu, weight_alpha);
      Update_SubK_isotropic(Kuv, qp, 0, 1, dphi, n_components, n_u_dofs, JxW, localE, localMu, weight_alpha);
      Update_SubK_isotropic(Kuw, qp, 0, 2, dphi, n_components, n_u_dofs, JxW, localE, localMu, weight_alpha);

      Update_SubK_isotropic(Kvu, qp, 1, 0, dphi, n_components, n_u_dofs, JxW, localE, localMu, weight_alpha);
      Update_SubK_isotropic(Kvv, qp, 1, 1, dphi, n_components, n_u_dofs, JxW, localE, localMu, weight_alpha);
      Update_SubK_isotropic(Kvw, qp, 1, 2, dphi, n_components, n_u_dofs, JxW, localE, localMu, weight_alpha);

      Update_SubK_isotropic(Kwu, qp, 2, 0, dphi, n_components, n_u_dofs, JxW, localE, localMu, weight_alpha);
      Update_SubK_isotropic(Kwv, qp, 2, 1, dphi, n_components, n_u_dofs, JxW, localE, localMu, weight_alpha);
      Update_SubK_isotropic(Kww, qp, 2, 2, dphi, n_components, n_u_dofs, JxW, localE, localMu, weight_alpha);

      Update_SubM(Muu, qp, phi, dim, n_u_dofs, n_u_dofs, JxW, localRho*weight_alpha);
      Update_SubM(Mvv, qp, phi, dim, n_v_dofs, n_v_dofs, JxW, localRho*weight_alpha);
      Update_SubM(Mww, qp, phi, dim, n_w_dofs, n_w_dofs, JxW, localRho*weight_alpha);

      Update_SubC(Cuu,Kuu,Muu,n_u_dofs, n_u_dofs, CK,CM);
      Update_SubC(Cuv,Kuv,Muu,n_u_dofs, n_v_dofs, CK,CM);
      Update_SubC(Cuw,Kuw,Muu,n_u_dofs, n_w_dofs, CK,CM);

      Update_SubC(Cvu,Kvu,Mvv,n_v_dofs, n_u_dofs, CK,CM);
      Update_SubC(Cvv,Kvv,Mvv,n_v_dofs, n_v_dofs, CK,CM);
      Update_SubC(Cvw,Kvw,Mvv,n_v_dofs, n_w_dofs, CK,CM);

      Update_SubC(Cwu,Kwu,Mww,n_w_dofs, n_u_dofs, CK,CM);
      Update_SubC(Cwv,Kwv,Mww,n_w_dofs, n_v_dofs, CK,CM);
      Update_SubC(Cww,Kww,Mww,n_w_dofs, n_w_dofs, CK,CM);

      perf_log.pop("Element Mass/Stiffness","Matrix element calculations");
    }
    perf_log.pop("Stiffness/Mass Matrix manipulations");
    // CArl-SSI: lumped mass (CM = 0 is assumed: C was built from the consistent M)
    if (s_lump_mass)
    {
      lump_rows(Muu, n_u_dofs); lump_rows(Mvv, n_v_dofs); lump_rows(Mww, n_w_dofs);
    }

    // Apply constraints
    perf_log.push("Constraints","Matrix element calculations");
    std::vector<unsigned int> dof_indicesC = dof_indices;
    std::vector<unsigned int> dof_indicesM = dof_indices;
    dof_map.heterogenously_constrain_element_matrix_and_vector(Ke, Fe, dof_indices);
    dof_map.constrain_element_matrix(Ce, dof_indicesC);
    dof_map.constrain_element_matrix(Me, dof_indicesM);
    perf_log.pop("Constraints","Matrix element calculations");

    perf_log.push("Adding elements");
    stiffness.add_matrix(Ke,dof_indices);
    force.add_vector(Fe,dof_indices);
    damping.add_matrix(Ce,dof_indices);
    Me.add(betaDeltat2,Ke);
    Me.add(gammaDeltat,Ce);
    mass.add_matrix(Me, dof_indices);
    system.matrix->add_matrix(Me, dof_indices);
    perf_log.pop("Adding elements");
  }
  mass.close();
  force.close();
  damping.close();
  stiffness.close();
  system.matrix->close();
}


// Dynamic elasticity with external traction
void assemble_dynamic_elasticity_with_weight_and_traction(libMesh::EquationSystems& es,
                const std::string& system_name, 
                weight_parameter_function& weight_mask,
                WeightFunctionSystemType system_type,
                int traction_boundary_id,
                std::vector<double> traction_density,
                carl::NewmarkParams* newmark,double CM,double CK)
{

  libmesh_assert_equal_to(system_name, "Dynamic Elasticity");

  libMesh::PerfLog perf_log ("Mass/Stiffness Matrix Assembly ",MASTER_bPerfLog_assemble_fem);

  perf_log.push("Preamble");

  //libMesh::Real deltat = input_params.deltat;
  //libMesh::Real beta = input_params.beta;
  //libMesh::Real gamma = input_params.gamma;
  PetscScalar betaDeltat2 = (1-newmark->alpha)*(newmark->beta)*(newmark->deltat)*(newmark->deltat);
  PetscScalar gammaDeltat = (newmark->gamma)*(newmark->deltat);

  const MeshBase & mesh = es.get_mesh();

  const unsigned int dim = mesh.mesh_dimension();

  // - Set up physical properties system ------------------------------------
  libMesh::ExplicitSystem& physical_param_system = es.get_system<libMesh::ExplicitSystem>("PhysicalConstants");
  const unsigned int young_var = physical_param_system.variable_number ("E");
  const unsigned int mu_var = physical_param_system.variable_number ("mu");
  const unsigned int rho_var = physical_param_system.variable_number ("rho");

  const libMesh::DofMap& physical_dof_map = physical_param_system.get_dof_map();
  std::vector<libMesh::dof_id_type> physical_dof_indices_var;

  // The DoF and values of the physical system
  const libMesh::Elem*  phys_elem   = *(mesh.active_local_elements_begin());
  physical_dof_map.dof_indices(phys_elem, physical_dof_indices_var, young_var);
  libMesh::Number localE = physical_param_system.current_solution(physical_dof_indices_var[0]);

  physical_dof_map.dof_indices(phys_elem, physical_dof_indices_var, mu_var);
  libMesh::Number localMu = physical_param_system.current_solution(physical_dof_indices_var[0]);

  physical_dof_map.dof_indices(phys_elem, physical_dof_indices_var, rho_var);
  libMesh::Number localRho = physical_param_system.current_solution(physical_dof_indices_var[0]);

  // - Set up elasticity system ---------------------------------------------
  /* [NEWMARK] */ libMesh::NewmarkSystem& system = es.get_system<libMesh::NewmarkSystem>("Dynamic Elasticity");
  ///* [IMPLICIT] */ libMesh::LinearImplicitSystem& system = es.get_system<libMesh::LinearImplicitSystem>("Elasticity");

  libMesh::SparseMatrix < libMesh::Number > & stiffness = system.get_matrix("stiffness");
  libMesh::SparseMatrix < libMesh::Number > & damping   = system.get_matrix("damping");
  libMesh::SparseMatrix < libMesh::Number > & mass      = system.get_matrix("mass");
  libMesh::NumericVector< libMesh::Number > & force     = system.get_vector("force");
  libMesh::DenseMatrix< libMesh::Number > zero_matrix;
  libMesh::SparseMatrix < libMesh::Number > & mass_tilde = system.add_matrix("mass_tilde");
  
  const unsigned int n_components = 3;
  const unsigned int u_var = system.variable_number("u");
  const unsigned int v_var = system.variable_number("v");
  const unsigned int w_var = system.variable_number("w");

  const DofMap & dof_map = system.get_dof_map();
  libMesh::FEType fe_type = dof_map.variable_type(u_var);

  // Set up pointers to FEBase's of dimension dim and FE type fe_type
  // -> 3D elements
  std::unique_ptr<libMesh::FEBase> fe (libMesh::FEBase::build(dim, fe_type));
  auto qrule_ptr = carl_build_qrule(dim, fe_type); libMesh::QBase& qrule = *qrule_ptr;
  fe->attach_quadrature_rule (&qrule);

  // -> Faces
  std::unique_ptr<libMesh::FEBase> fe_face (libMesh::FEBase::build(dim, fe_type));
  auto qface_ptr = carl_build_qrule(dim-1, fe_type); libMesh::QBase& qface = *qface_ptr;
  fe_face->attach_quadrature_rule (&qface);

  // -> Face traction
  libMesh::DenseVector<libMesh::Number> g_vec(3);
  g_vec(0) = traction_density[0];
  g_vec(1) = traction_density[1];
  g_vec(2) = traction_density[2];
  libMesh::Real amp_n = sqrt(g_vec(0)*g_vec(0)+g_vec(1)*g_vec(1)+g_vec(2)*g_vec(2));

  // Jacobian
  const std::vector<libMesh::Real>& JxW = fe->get_JxW();

  // Shape functions derivatives
  const std::vector<std::vector<libMesh::Real>> & phi = fe->get_phi();
  const std::vector<std::vector<libMesh::RealGradient> >& dphi = fe->get_dphi();

  // Quadrature points
  const std::vector<libMesh::Point>& qp_points = fe->get_xyz();

  // Face Jacobian
  const std::vector<libMesh::Real> & JxW_face = fe_face->get_JxW();

  // Face shape functions
  const std::vector<std::vector<libMesh::Real> > & phi_face = fe_face->get_phi();

  // Face quadrature points
  const std::vector<libMesh::Point>& qp_face_points = fe_face->get_xyz();

  // Weights for the Arlequin method
  double weight_alpha = 1;

  libMesh::DenseMatrix<libMesh::Number> Ke;
  libMesh::DenseMatrix<libMesh::Number> Ce;
  libMesh::DenseMatrix<libMesh::Number> Me;
  libMesh::DenseVector<libMesh::Number> Fe;

  libMesh::DenseSubMatrix<libMesh::Number>
  Kuu(Ke), Kuv(Ke), Kuw(Ke),
  Kvu(Ke), Kvv(Ke), Kvw(Ke),
  Kwu(Ke), Kwv(Ke), Kww(Ke);

  libMesh::DenseSubMatrix<libMesh::Number>
  Cuu(Ce), Cuv(Ce), Cuw(Ce),
  Cvu(Ce), Cvv(Ce), Cvw(Ce),
  Cwu(Ce), Cwv(Ce), Cww(Ce);

  libMesh::DenseSubMatrix<libMesh::Number>
  Muu(Me), Muv(Me), Muw(Me),
  Mvu(Me), Mvv(Me), Mvw(Me),
  Mwu(Me), Mwv(Me), Mww(Me);

  libMesh::DenseSubVector<libMesh::Number>
  Fu(Fe),
  Fv(Fe),
  Fw(Fe);

  std::vector<libMesh::dof_id_type> dof_indices;
  std::vector<libMesh::dof_id_type> dof_indices_u;
  std::vector<libMesh::dof_id_type> dof_indices_v;
  std::vector<libMesh::dof_id_type> dof_indices_w;  

  libMesh::MeshBase::const_element_iterator       el     = mesh.active_local_elements_begin();
  const libMesh::MeshBase::const_element_iterator end_el = mesh.active_local_elements_end();

  perf_log.pop("Preamble");

  // For each element
  for ( ; el != end_el; ++el)
  {
    // Get its pointer
    const libMesh::Elem* elem = *el;
    // CArl-SSI: read the material of THIS element.  It used to be read once,
    // from the first local element, which is wrong for a heterogeneous mesh and,
    // in parallel, differs from rank to rank.
    physical_dof_map.dof_indices(elem, physical_dof_indices_var, young_var);
    localE = physical_param_system.current_solution(physical_dof_indices_var[0]);
    physical_dof_map.dof_indices(elem, physical_dof_indices_var, mu_var);
    localMu = physical_param_system.current_solution(physical_dof_indices_var[0]);
    physical_dof_map.dof_indices(elem, physical_dof_indices_var, rho_var);
    localRho = physical_param_system.current_solution(physical_dof_indices_var[0]);

    perf_log.push("Define DoF");
    // The total DoF indices, and those associated to each variable
    
    dof_map.dof_indices (elem, dof_indices);
    dof_map.dof_indices (elem, dof_indices_u, u_var);
    dof_map.dof_indices (elem, dof_indices_v, v_var);
    dof_map.dof_indices (elem, dof_indices_w, w_var);

    const unsigned int n_dofs   = dof_indices.size();
    const unsigned int n_u_dofs = dof_indices_u.size();
    const unsigned int n_v_dofs = dof_indices_v.size();
    const unsigned int n_w_dofs = dof_indices_w.size();

    perf_log.pop("Define DoF");

    // Restart the FE to the "geometry" of the element
    // -> Determines quadrature points, shape functions ...
    // !!! User can change the points to be used (can use other mesh's points
    //    instead of the quadrature points)
    fe->reinit (elem);

    perf_log.push("Matrix manipulations");
    Ke.resize (n_dofs, n_dofs);
    Ce.resize (n_dofs, n_dofs);
    Me.resize (n_dofs, n_dofs);
    Fe.resize (n_dofs);
    //zero_matrix.resize(n_dofs, n_dofs);

        // Set the positions of the sub-matrices
    Kuu.reposition (u_var*n_u_dofs, u_var*n_u_dofs, n_u_dofs, n_u_dofs);
    Kuv.reposition (u_var*n_u_dofs, v_var*n_v_dofs, n_u_dofs, n_v_dofs);
    Kuw.reposition (u_var*n_u_dofs, w_var*n_w_dofs, n_u_dofs, n_w_dofs);

    Kvu.reposition (v_var*n_v_dofs, u_var*n_u_dofs, n_v_dofs, n_u_dofs);
    Kvv.reposition (v_var*n_v_dofs, v_var*n_v_dofs, n_v_dofs, n_v_dofs);
    Kvw.reposition (v_var*n_v_dofs, w_var*n_w_dofs, n_v_dofs, n_w_dofs);

    Kwu.reposition (w_var*n_w_dofs, u_var*n_u_dofs, n_w_dofs, n_u_dofs);
    Kwv.reposition (w_var*n_w_dofs, v_var*n_v_dofs, n_w_dofs, n_v_dofs);
    Kww.reposition (w_var*n_w_dofs, w_var*n_w_dofs, n_w_dofs, n_w_dofs);

    // Set the positions of the sub-matrices
    Cuu.reposition (u_var*n_u_dofs, u_var*n_u_dofs, n_u_dofs, n_u_dofs);
    Cuv.reposition (u_var*n_u_dofs, v_var*n_v_dofs, n_u_dofs, n_v_dofs);
    Cuw.reposition (u_var*n_u_dofs, w_var*n_w_dofs, n_u_dofs, n_w_dofs);

    Cvu.reposition (v_var*n_v_dofs, u_var*n_u_dofs, n_v_dofs, n_u_dofs);
    Cvv.reposition (v_var*n_v_dofs, v_var*n_v_dofs, n_v_dofs, n_v_dofs);
    Cvw.reposition (v_var*n_v_dofs, w_var*n_w_dofs, n_v_dofs, n_w_dofs);

    Cwu.reposition (w_var*n_w_dofs, u_var*n_u_dofs, n_w_dofs, n_u_dofs);
    Cwv.reposition (w_var*n_w_dofs, v_var*n_v_dofs, n_w_dofs, n_v_dofs);
    Cww.reposition (w_var*n_w_dofs, w_var*n_w_dofs, n_w_dofs, n_w_dofs);

    // Set the positions of the sub-matrices
    Muu.reposition (u_var*n_u_dofs, u_var*n_u_dofs, n_u_dofs, n_u_dofs);
    Muv.reposition (u_var*n_u_dofs, v_var*n_v_dofs, n_u_dofs, n_v_dofs);
    Muw.reposition (u_var*n_u_dofs, w_var*n_w_dofs, n_u_dofs, n_w_dofs);

    Mvu.reposition (v_var*n_v_dofs, u_var*n_u_dofs, n_v_dofs, n_u_dofs);
    Mvv.reposition (v_var*n_v_dofs, v_var*n_v_dofs, n_v_dofs, n_v_dofs);
    Mvw.reposition (v_var*n_v_dofs, w_var*n_w_dofs, n_v_dofs, n_w_dofs);

    Mwu.reposition (w_var*n_w_dofs, u_var*n_u_dofs, n_w_dofs, n_u_dofs);
    Mwv.reposition (w_var*n_w_dofs, v_var*n_v_dofs, n_w_dofs, n_v_dofs);
    Mww.reposition (w_var*n_w_dofs, w_var*n_w_dofs, n_w_dofs, n_w_dofs);

    Fu.reposition (u_var*n_u_dofs, n_u_dofs);
    Fv.reposition (v_var*n_u_dofs, n_v_dofs);
    Fw.reposition (w_var*n_u_dofs, n_w_dofs);

    perf_log.push("Stiffness/Mass Matrix manipulations");

    // For each quadrature point determinate the sub-matrices elements
    for (unsigned int qp=0; qp<qrule.n_points(); qp++)
    {

      perf_log.push("Element Mass/Stiffness","Matrix element calculations");
      weight_alpha = weight_mask.get_alpha(carl_alpha_point(qp_points[qp], elem),system_type);

      // Internal tension
      Update_SubK_isotropic(Kuu, qp, 0, 0, dphi, n_components, n_u_dofs, JxW, localE, localMu, weight_alpha);
      Update_SubK_isotropic(Kuv, qp, 0, 1, dphi, n_components, n_u_dofs, JxW, localE, localMu, weight_alpha);
      Update_SubK_isotropic(Kuw, qp, 0, 2, dphi, n_components, n_u_dofs, JxW, localE, localMu, weight_alpha);

      Update_SubK_isotropic(Kvu, qp, 1, 0, dphi, n_components, n_u_dofs, JxW, localE, localMu, weight_alpha);
      Update_SubK_isotropic(Kvv, qp, 1, 1, dphi, n_components, n_u_dofs, JxW, localE, localMu, weight_alpha);
      Update_SubK_isotropic(Kvw, qp, 1, 2, dphi, n_components, n_u_dofs, JxW, localE, localMu, weight_alpha);

      Update_SubK_isotropic(Kwu, qp, 2, 0, dphi, n_components, n_u_dofs, JxW, localE, localMu, weight_alpha);
      Update_SubK_isotropic(Kwv, qp, 2, 1, dphi, n_components, n_u_dofs, JxW, localE, localMu, weight_alpha);
      Update_SubK_isotropic(Kww, qp, 2, 2, dphi, n_components, n_u_dofs, JxW, localE, localMu, weight_alpha);

      Update_SubM(Muu, qp, phi, dim, n_u_dofs, n_u_dofs, JxW, localRho*weight_alpha);
      Update_SubM(Mvv, qp, phi, dim, n_v_dofs, n_v_dofs, JxW, localRho*weight_alpha);
      Update_SubM(Mww, qp, phi, dim, n_w_dofs, n_w_dofs, JxW, localRho*weight_alpha);

      Update_SubC(Cuu,Kuu,Muu,n_u_dofs, n_u_dofs, CK,CM);
      Update_SubC(Cuv,Kuv,Muu,n_u_dofs, n_v_dofs, CK,CM);
      Update_SubC(Cuw,Kuw,Muu,n_u_dofs, n_w_dofs, CK,CM);

      Update_SubC(Cvu,Kvu,Mvv,n_v_dofs, n_u_dofs, CK,CM);
      Update_SubC(Cvv,Kvv,Mvv,n_v_dofs, n_v_dofs, CK,CM);
      Update_SubC(Cvw,Kvw,Mvv,n_v_dofs, n_w_dofs, CK,CM);

      Update_SubC(Cwu,Kwu,Mww,n_w_dofs, n_u_dofs, CK,CM);
      Update_SubC(Cwv,Kwv,Mww,n_w_dofs, n_v_dofs, CK,CM);
      Update_SubC(Cww,Kww,Mww,n_w_dofs, n_w_dofs, CK,CM);

      perf_log.pop("Element Mass/Stiffness","Matrix element calculations");
    }

    // Assemble the traction
    for (unsigned int side=0; side<elem->n_sides(); side++)
    {
      if (elem->neighbor_ptr(side) == libmesh_nullptr)
      {
        fe_face->reinit(elem, side);

        // Apply a traction
        for (unsigned int qp=0; qp<qface.n_points(); qp++)
        {
          weight_alpha = weight_mask.get_alpha(carl_alpha_point(qp_face_points[qp], elem),system_type);

          if (mesh.get_boundary_info().has_boundary_id(elem, side, traction_boundary_id))
          { 
            for (unsigned int dof_iii=0; dof_iii<n_u_dofs; dof_iii++)
            {
              Fu(dof_iii) += amp_n * weight_alpha * JxW_face[qp] * (g_vec(0) * phi_face[dof_iii][qp]);
              Fv(dof_iii) += amp_n * weight_alpha * JxW_face[qp] * (g_vec(1) * phi_face[dof_iii][qp]);
              Fw(dof_iii) += amp_n * weight_alpha * JxW_face[qp] * (g_vec(2) * phi_face[dof_iii][qp]);
            }
          }
        }
      }
    }
    perf_log.pop("Stiffness/Mass Matrix manipulations");
    // CArl-SSI: lumped mass (CM = 0 is assumed: C was built from the consistent M)
    if (s_lump_mass)
    {
      lump_rows(Muu, n_u_dofs); lump_rows(Mvv, n_v_dofs); lump_rows(Mww, n_w_dofs);
    }

    // Apply constraints
    perf_log.push("Constraints","Matrix element calculations");
    std::vector<unsigned int> dof_indicesC = dof_indices;
    std::vector<unsigned int> dof_indicesM = dof_indices;
    dof_map.heterogenously_constrain_element_matrix_and_vector(Ke, Fe, dof_indices);
    dof_map.constrain_element_matrix(Ce, dof_indicesC);
    dof_map.constrain_element_matrix(Me, dof_indicesM);
    perf_log.pop("Constraints","Matrix element calculations");

    perf_log.push("Adding elements");
    stiffness.add_matrix(Ke,dof_indices);
    force.add_vector(Fe,dof_indices);
    damping.add_matrix(Ce,dof_indices);
    Me.add(betaDeltat2,Ke);
    Me.add(gammaDeltat,Ce);
    mass.add_matrix(Me, dof_indices);
    system.matrix->add_matrix(Me, dof_indices);
    perf_log.pop("Adding elements");
  }
  mass.close();
  force.close();
  damping.close();
  stiffness.close();
  system.matrix->close();

}

// Dynamic elasticity with bending force
void assemble_dynamic_elasticity_with_weight_and_bending(libMesh::EquationSystems& es, const std::string& system_name,
weight_parameter_function& weight_mask, WeightFunctionSystemType system_type,
int traction_boundary_id, std::vector<double> traction_density, carl::NewmarkParams* newmark,double CM,double CK){

  libmesh_assert_equal_to(system_name, "Dynamic Elasticity");

  libMesh::PerfLog perf_log ("Mass/Stiffness Matrix Assembly ",MASTER_bPerfLog_assemble_fem);

  perf_log.push("Preamble");

  //libMesh::Real deltat = input_params.deltat;
  //libMesh::Real beta = input_params.beta;
  //libMesh::Real gamma = input_params.gamma;
  PetscScalar betaDeltat2 = (1-newmark->alpha)*(newmark->beta)*(newmark->deltat)*(newmark->deltat);
  PetscScalar gammaDeltat = (newmark->gamma)*(newmark->deltat);


  const MeshBase & mesh = es.get_mesh();

  const unsigned int dim = mesh.mesh_dimension();

  // - Set up physical properties system ------------------------------------
  libMesh::ExplicitSystem& physical_param_system = es.get_system<libMesh::ExplicitSystem>("PhysicalConstants");
  const unsigned int young_var = physical_param_system.variable_number ("E");
  const unsigned int mu_var = physical_param_system.variable_number ("mu");
  const unsigned int rho_var = physical_param_system.variable_number ("rho");

  const libMesh::DofMap& physical_dof_map = physical_param_system.get_dof_map();
  std::vector<libMesh::dof_id_type> physical_dof_indices_var;

  // The DoF and values of the physical system
  const libMesh::Elem*  phys_elem   = *(mesh.active_local_elements_begin());
  physical_dof_map.dof_indices(phys_elem, physical_dof_indices_var, young_var);
  libMesh::Number localE = physical_param_system.current_solution(physical_dof_indices_var[0]);

  physical_dof_map.dof_indices(phys_elem, physical_dof_indices_var, mu_var);
  libMesh::Number localMu = physical_param_system.current_solution(physical_dof_indices_var[0]);

  physical_dof_map.dof_indices(phys_elem, physical_dof_indices_var, rho_var);
  libMesh::Number localRho = physical_param_system.current_solution(physical_dof_indices_var[0]);

  // - Set up elasticity system ---------------------------------------------
  /* [NEWMARK] */ libMesh::NewmarkSystem& system = es.get_system<libMesh::NewmarkSystem>("Dynamic Elasticity");
  ///* [IMPLICIT] */ libMesh::LinearImplicitSystem& system = es.get_system<libMesh::LinearImplicitSystem>("Dynamic Elasticity");

  libMesh::SparseMatrix < libMesh::Number > & stiffness = system.get_matrix("stiffness");
  libMesh::SparseMatrix < libMesh::Number > & damping   = system.get_matrix("damping");
  libMesh::SparseMatrix < libMesh::Number > & mass      = system.get_matrix("mass");
  libMesh::NumericVector< libMesh::Number > & force     = system.get_vector("force");
  libMesh::DenseMatrix< libMesh::Number > zero_matrix;
  libMesh::SparseMatrix < libMesh::Number > & mass_tilde = system.add_matrix("mass_tilde");
  
  const unsigned int n_components = 3;
  const unsigned int u_var = system.variable_number("u");
  const unsigned int v_var = system.variable_number("v");
  const unsigned int w_var = system.variable_number("w");

  const DofMap & dof_map = system.get_dof_map();
  libMesh::FEType fe_type = dof_map.variable_type(u_var);

  // Set up pointers to FEBase's of dimension dim and FE type fe_type
  // -> 3D elements
  std::unique_ptr<libMesh::FEBase> fe (libMesh::FEBase::build(dim, fe_type));
  auto qrule_ptr = carl_build_qrule(dim, fe_type); libMesh::QBase& qrule = *qrule_ptr;
  fe->attach_quadrature_rule (&qrule);

  // -> Faces
  std::unique_ptr<libMesh::FEBase> fe_face (libMesh::FEBase::build(dim, fe_type));
  auto qface_ptr = carl_build_qrule(dim-1, fe_type); libMesh::QBase& qface = *qface_ptr;
  fe_face->attach_quadrature_rule (&qface);

  // -> Face traction
  libMesh::DenseVector<libMesh::Number> g_vec(3);
  g_vec(0) = traction_density[0];
  g_vec(1) = traction_density[1];
  g_vec(2) = traction_density[2];
  libMesh::Real amp_n = sqrt(g_vec(0)*g_vec(0)+g_vec(1)*g_vec(1)+g_vec(2)*g_vec(2));

  // Jacobian
  const std::vector<libMesh::Real>& JxW = fe->get_JxW();

  // Shape functions derivatives
  const std::vector<std::vector<libMesh::Real>> & phi = fe->get_phi();
  const std::vector<std::vector<libMesh::RealGradient> >& dphi = fe->get_dphi();

  // Quadrature points
  const std::vector<libMesh::Point>& qp_points = fe->get_xyz();

  // Face Jacobian
  const std::vector<libMesh::Real> & JxW_face = fe_face->get_JxW();

  // Face shape functions
  const std::vector<std::vector<libMesh::Real> > & phi_face = fe_face->get_phi();

  // Face quadrature points
  const std::vector<libMesh::Point>& qp_face_points = fe_face->get_xyz();

  // Weights for the Arlequin method
  double weight_alpha = 1;

  libMesh::DenseMatrix<libMesh::Number> Ke;
  libMesh::DenseMatrix<libMesh::Number> Ce;
  libMesh::DenseMatrix<libMesh::Number> Me;
  libMesh::DenseVector<libMesh::Number> Fe;

  libMesh::DenseSubMatrix<libMesh::Number>
  Kuu(Ke), Kuv(Ke), Kuw(Ke),
  Kvu(Ke), Kvv(Ke), Kvw(Ke),
  Kwu(Ke), Kwv(Ke), Kww(Ke);

  libMesh::DenseSubMatrix<libMesh::Number>
  Cuu(Ce), Cuv(Ce), Cuw(Ce),
  Cvu(Ce), Cvv(Ce), Cvw(Ce),
  Cwu(Ce), Cwv(Ce), Cww(Ce);

  libMesh::DenseSubMatrix<libMesh::Number>
  Muu(Me), Mvv(Me), Mww(Me);

  libMesh::DenseSubVector<libMesh::Number>
  Fu(Fe),
  Fv(Fe),
  Fw(Fe);

  std::vector<libMesh::dof_id_type> dof_indices;
  std::vector<libMesh::dof_id_type> dof_indices_u;
  std::vector<libMesh::dof_id_type> dof_indices_v;
  std::vector<libMesh::dof_id_type> dof_indices_w;  

  libMesh::MeshBase::const_element_iterator       el     = mesh.active_local_elements_begin();
  const libMesh::MeshBase::const_element_iterator end_el = mesh.active_local_elements_end();

  perf_log.pop("Preamble");

  // For each element
  for ( ; el != end_el; ++el)
  {
    // Get its pointer
    const libMesh::Elem* elem = *el;
    // CArl-SSI: read the material of THIS element.  It used to be read once,
    // from the first local element, which is wrong for a heterogeneous mesh and,
    // in parallel, differs from rank to rank.
    physical_dof_map.dof_indices(elem, physical_dof_indices_var, young_var);
    localE = physical_param_system.current_solution(physical_dof_indices_var[0]);
    physical_dof_map.dof_indices(elem, physical_dof_indices_var, mu_var);
    localMu = physical_param_system.current_solution(physical_dof_indices_var[0]);
    physical_dof_map.dof_indices(elem, physical_dof_indices_var, rho_var);
    localRho = physical_param_system.current_solution(physical_dof_indices_var[0]);

    perf_log.push("Define DoF");
    // The total DoF indices, and those associated to each variable
    
    dof_map.dof_indices (elem, dof_indices);
    dof_map.dof_indices (elem, dof_indices_u, u_var);
    dof_map.dof_indices (elem, dof_indices_v, v_var);
    dof_map.dof_indices (elem, dof_indices_w, w_var);

    const unsigned int n_dofs   = dof_indices.size();
    const unsigned int n_u_dofs = dof_indices_u.size();
    const unsigned int n_v_dofs = dof_indices_v.size();
    const unsigned int n_w_dofs = dof_indices_w.size();

    perf_log.pop("Define DoF");

    // Restart the FE to the "geometry" of the element
    // -> Determines quadrature points, shape functions ...
    // !!! User can change the points to be used (can use other mesh's points
    //    instead of the quadrature points)
    fe->reinit (elem);

    perf_log.push("Matrix manipulations");
    Ke.resize (n_dofs, n_dofs);
    Ce.resize (n_dofs, n_dofs);
    Me.resize (n_dofs, n_dofs);
    Fe.resize (n_dofs);
    //zero_matrix.resize(n_dofs, n_dofs);

        // Set the positions of the sub-matrices
    Kuu.reposition (u_var*n_u_dofs, u_var*n_u_dofs, n_u_dofs, n_u_dofs);
    Kuv.reposition (u_var*n_u_dofs, v_var*n_v_dofs, n_u_dofs, n_v_dofs);
    Kuw.reposition (u_var*n_u_dofs, w_var*n_w_dofs, n_u_dofs, n_w_dofs);

    Kvu.reposition (v_var*n_v_dofs, u_var*n_u_dofs, n_v_dofs, n_u_dofs);
    Kvv.reposition (v_var*n_v_dofs, v_var*n_v_dofs, n_v_dofs, n_v_dofs);
    Kvw.reposition (v_var*n_v_dofs, w_var*n_w_dofs, n_v_dofs, n_w_dofs);

    Kwu.reposition (w_var*n_w_dofs, u_var*n_u_dofs, n_w_dofs, n_u_dofs);
    Kwv.reposition (w_var*n_w_dofs, v_var*n_v_dofs, n_w_dofs, n_v_dofs);
    Kww.reposition (w_var*n_w_dofs, w_var*n_w_dofs, n_w_dofs, n_w_dofs);

    // Set the positions of the sub-matrices
    Cuu.reposition (u_var*n_u_dofs, u_var*n_u_dofs, n_u_dofs, n_u_dofs);
    Cuv.reposition (u_var*n_u_dofs, v_var*n_v_dofs, n_u_dofs, n_v_dofs);
    Cuw.reposition (u_var*n_u_dofs, w_var*n_w_dofs, n_u_dofs, n_w_dofs);

    Cvu.reposition (v_var*n_v_dofs, u_var*n_u_dofs, n_v_dofs, n_u_dofs);
    Cvv.reposition (v_var*n_v_dofs, v_var*n_v_dofs, n_v_dofs, n_v_dofs);
    Cvw.reposition (v_var*n_v_dofs, w_var*n_w_dofs, n_v_dofs, n_w_dofs);

    Cwu.reposition (w_var*n_w_dofs, u_var*n_u_dofs, n_w_dofs, n_u_dofs);
    Cwv.reposition (w_var*n_w_dofs, v_var*n_v_dofs, n_w_dofs, n_v_dofs);
    Cww.reposition (w_var*n_w_dofs, w_var*n_w_dofs, n_w_dofs, n_w_dofs);

    // Set the positions of the sub-matrices
    Muu.reposition (u_var*n_u_dofs, u_var*n_u_dofs, n_u_dofs, n_u_dofs);
    Mvv.reposition (v_var*n_v_dofs, v_var*n_v_dofs, n_v_dofs, n_v_dofs);
    Mww.reposition (w_var*n_w_dofs, w_var*n_w_dofs, n_w_dofs, n_w_dofs);

    Fu.reposition (u_var*n_u_dofs, n_u_dofs);
    Fv.reposition (v_var*n_v_dofs, n_v_dofs);
    Fw.reposition (w_var*n_w_dofs, n_w_dofs);

    perf_log.push("Stiffness/Mass Matrix manipulations");

    // For each quadrature point determinate the sub-matrices elements
    for (unsigned int qp=0; qp<qrule.n_points(); qp++)
    {

      perf_log.push("Element Mass/Stiffness","Matrix element calculations");
      weight_alpha = weight_mask.get_alpha(carl_alpha_point(qp_points[qp], elem),system_type);

      // Internal tension
      Update_SubK_isotropic(Kuu, qp, 0, 0, dphi, n_components, n_u_dofs, JxW, localE, localMu, weight_alpha);
      Update_SubK_isotropic(Kuv, qp, 0, 1, dphi, n_components, n_u_dofs, JxW, localE, localMu, weight_alpha);
      Update_SubK_isotropic(Kuw, qp, 0, 2, dphi, n_components, n_u_dofs, JxW, localE, localMu, weight_alpha);

      Update_SubK_isotropic(Kvu, qp, 1, 0, dphi, n_components, n_u_dofs, JxW, localE, localMu, weight_alpha);
      Update_SubK_isotropic(Kvv, qp, 1, 1, dphi, n_components, n_u_dofs, JxW, localE, localMu, weight_alpha);
      Update_SubK_isotropic(Kvw, qp, 1, 2, dphi, n_components, n_u_dofs, JxW, localE, localMu, weight_alpha);

      Update_SubK_isotropic(Kwu, qp, 2, 0, dphi, n_components, n_u_dofs, JxW, localE, localMu, weight_alpha);
      Update_SubK_isotropic(Kwv, qp, 2, 1, dphi, n_components, n_u_dofs, JxW, localE, localMu, weight_alpha);
      Update_SubK_isotropic(Kww, qp, 2, 2, dphi, n_components, n_u_dofs, JxW, localE, localMu, weight_alpha);

      Update_SubM(Muu, qp, phi, dim, n_u_dofs, n_u_dofs, JxW, localRho*weight_alpha);
      Update_SubM(Mvv, qp, phi, dim, n_v_dofs, n_v_dofs, JxW, localRho*weight_alpha);
      Update_SubM(Mww, qp, phi, dim, n_w_dofs, n_w_dofs, JxW, localRho*weight_alpha);

      Update_SubC(Cuu,Kuu,Muu,n_u_dofs, n_u_dofs, CK,CM);
      Update_SubC(Cuv,Kuv,Muu,n_u_dofs, n_v_dofs, CK,CM);
      Update_SubC(Cuw,Kuw,Muu,n_u_dofs, n_w_dofs, CK,CM);

      Update_SubC(Cvu,Kvu,Mvv,n_v_dofs, n_u_dofs, CK,CM);
      Update_SubC(Cvv,Kvv,Mvv,n_v_dofs, n_v_dofs, CK,CM);
      Update_SubC(Cvw,Kvw,Mvv,n_v_dofs, n_w_dofs, CK,CM);

      Update_SubC(Cwu,Kwu,Mww,n_w_dofs, n_u_dofs, CK,CM);
      Update_SubC(Cwv,Kwv,Mww,n_w_dofs, n_v_dofs, CK,CM);
      Update_SubC(Cww,Kww,Mww,n_w_dofs, n_w_dofs, CK,CM);


      perf_log.pop("Element Mass/Stiffness","Matrix element calculations");
    }

    // Assemble the traction
    for (unsigned int side=0; side<elem->n_sides(); side++)
    {
      if (elem->neighbor_ptr(side) == libmesh_nullptr)
      {
        fe_face->reinit(elem, side);

        // Apply a traction
        for (unsigned int qp=0; qp<qface.n_points(); qp++)
        {
          weight_alpha = weight_mask.get_alpha(carl_alpha_point(qp_face_points[qp], elem),system_type);
          if (mesh.get_boundary_info().has_boundary_id(elem, side, traction_boundary_id))
          { 
            for (unsigned int dof_iii=0; dof_iii<n_u_dofs; dof_iii++)
            {
              Fu(dof_iii) += amp_n * weight_alpha * JxW_face[qp] * (g_vec(0) * phi_face[dof_iii][qp]);
              Fv(dof_iii) += amp_n * weight_alpha * JxW_face[qp] * (g_vec(1) * phi_face[dof_iii][qp]);
              Fw(dof_iii) += amp_n * weight_alpha * JxW_face[qp] * (g_vec(2) * phi_face[dof_iii][qp]);
            }
          }
        }
      }
    }
    perf_log.pop("Stiffness/Mass Matrix manipulations");
    // CArl-SSI: lumped mass (CM = 0 is assumed: C was built from the consistent M)
    if (s_lump_mass)
    {
      lump_rows(Muu, n_u_dofs); lump_rows(Mvv, n_v_dofs); lump_rows(Mww, n_w_dofs);
    }

    // Apply constraints
    perf_log.push("Constraints","Matrix element calculations");
    std::vector<unsigned int> dof_indicesC = dof_indices;
    std::vector<unsigned int> dof_indicesM = dof_indices;
    dof_map.heterogenously_constrain_element_matrix_and_vector(Me, Fe, dof_indices);
    dof_map.constrain_element_matrix(Ce, dof_indicesC);
    dof_map.constrain_element_matrix(Ke, dof_indicesM);
    perf_log.pop("Constraints","Matrix element calculations");

    perf_log.push("Adding elements");
    stiffness.add_matrix(Ke,dof_indices);
    force.add_vector(Fe,dof_indices);
    damping.add_matrix(Ce,dof_indices);
    Me.add(betaDeltat2,Ke);
    Me.add(gammaDeltat,Ce);
    mass.add_matrix(Me, dof_indices);
    system.matrix->add_matrix(Me, dof_indices);
    perf_log.pop("Adding elements");
  }
  mass.close();
  force.close();
  damping.close();
  stiffness.close();
  system.matrix->close();

}

// Function Prototype.  This function will be used to apply the
// initial conditions.
void apply_initial(EquationSystems & es,
                   const std::string & system_name,
                   const bool & zeroed,
                   const std::string& dis_vec_name,
                   const std::string& vel_vec_name,
                   const std::string& acc_vec_name,
                   Parallel::Communicator& WorldComm)

{
  libmesh_assert_equal_to(system_name, "Dynamic Elasticity");

  // Get a reference to our system, as before
  NewmarkSystem & t_system = es.get_system<NewmarkSystem> (system_name);
  
  NumericVector<Number> & dis_vec  = t_system.get_vector("displacement");
  NumericVector<Number> & vel_vec  = t_system.get_vector("velocity");
  NumericVector<Number> & acc_vec  = t_system.get_vector("acceleration");
  dis_vec.zero();
  vel_vec.zero();
  acc_vec.zero();
  // Numeric vectors for the pressure, velocity and acceleration
  // values.
  if (!zeroed) {
    Vec dis_vec_PETSC, vel_vec_PETSC, acc_vec_PETSC;
    VecCreate(WorldComm.get(),&dis_vec_PETSC);
    VecCreate(WorldComm.get(),&vel_vec_PETSC);
    VecCreate(WorldComm.get(),&acc_vec_PETSC);
    carl::read_PETSC_vector(dis_vec_PETSC,dis_vec_name,WorldComm.get());
    carl::read_PETSC_vector(vel_vec_PETSC,vel_vec_name,WorldComm.get());
    carl::read_PETSC_vector(acc_vec_PETSC,acc_vec_name,WorldComm.get());
    PetscVector<Number> dis_vec(dis_vec_PETSC,WorldComm);
    PetscVector<Number> vel_vec(vel_vec_PETSC,WorldComm);
    PetscVector<Number> acc_vec(acc_vec_PETSC,WorldComm);
  }
}

void update_dynamic_rhs(libMesh::EquationSystems& es,
                const std::string& system_name, 
                weight_parameter_function& weight_mask,
                WeightFunctionSystemType system_type, 
                double amp_n,
                const std::string& stf_mat_file,
                const std::string& fex_vec_name,
                const std::string& dis_vec_name,
                const std::string& vel_vec_name,
                const std::string& acc_vec_name,
                Parallel::Communicator& WorldComm,
                double deltat,
                double beta)
{
  libmesh_assert_equal_to(system_name, "Dynamic Elasticity");

  PerfLog perf_log ("Mass/Stiffness Matrix Assembly ",MASTER_bPerfLog_assemble_fem);

  perf_log.push("Preamble");
  
  //libMesh::Real deltat = input_params.deltat;
  //libMesh::Real beta = input_params.beta;
  //libMesh::Real gamma = input_params.gamma;
  PetscScalar betaDeltat2 = beta*deltat*deltat;

  const MeshBase & mesh = es.get_mesh();

  const unsigned int dim = mesh.mesh_dimension();
  
  // - Set up elasticity system ---------------------------------------------
  NewmarkSystem& system = es.get_system<NewmarkSystem>("Dynamic Elasticity");

  Vec dis_vec_PETSC;
  Vec vel_vec_PETSC;
  Vec acc_vec_PETSC;
  Vec fex_vec_PETSC;
  Mat stf_mat_PETSC;
  VecCreate(WorldComm.get(),&dis_vec_PETSC);
  VecCreate(WorldComm.get(),&vel_vec_PETSC);
  VecCreate(WorldComm.get(),&acc_vec_PETSC);
  VecCreate(WorldComm.get(),&fex_vec_PETSC);
  MatCreate(WorldComm.get(),&stf_mat_PETSC);
  carl::read_PETSC_vector(dis_vec_PETSC,dis_vec_name,WorldComm.get());
  carl::read_PETSC_vector(vel_vec_PETSC,vel_vec_name,WorldComm.get());
  carl::read_PETSC_vector(acc_vec_PETSC,acc_vec_name,WorldComm.get());
  carl::read_PETSC_vector(fex_vec_PETSC,fex_vec_name,WorldComm.get());
  carl::read_PETSC_matrix(stf_mat_PETSC,stf_mat_file,WorldComm.get());
  PetscVector<Number> dis_vec(dis_vec_PETSC,WorldComm);
  PetscVector<Number> vel_vec(vel_vec_PETSC,WorldComm);
  PetscVector<Number> acc_vec(acc_vec_PETSC,WorldComm);
  PetscVector<Number> fex_vec(fex_vec_PETSC,WorldComm);
  PetscMatrix<Number> stf_mat(stf_mat_PETSC,WorldComm);

  // Zeroes the rhs
  system.rhs->zero();

  // update external force amplitude
  fex_vec.scale(amp_n);

  // compute auxiliary vectors rhs_m
  libMesh::Real a0 = deltat*deltat*(0.5-beta);

  // Compute correction with displacement predictor
  dis_vec.scale(-1.);
  dis_vec.add(-deltat, vel_vec);
  dis_vec.add(-a0, acc_vec);

  system.rhs->add(fex_vec);
  system.rhs->add_vector(dis_vec,stf_mat);

  // --- Cleanup!
  VecDestroy(&dis_vec_PETSC);
  VecDestroy(&vel_vec_PETSC);
  VecDestroy(&acc_vec_PETSC);
  VecDestroy(&fex_vec_PETSC);
  MatDestroy(&stf_mat_PETSC);

  return;
}


// --- Time_Mono dynamic scheme (R. Ruyssen) ------------------------------------
// Assembles the mass, damping and stiffness matrices of a libMesh::NewmarkSystem
// named "Dynamic".  The damping matrix is allocated and zeroed but never filled:
// the Time_Mono scheme is undamped, and NewmarkSystem::compute_matrix() still
// needs "damping" to exist with the right sparsity pattern.
void assemble_matrices_dynamic_with_weight(  libMesh::EquationSystems& es,
                          const std::string& system_name,
                          weight_parameter_function& weight_mask,
                          WeightFunctionSystemType system_type)
{
  // It is a good idea to make sure we are assembling
    // the proper system.
  libmesh_assert_equal_to(system_name, "Dynamic");

  libMesh::PerfLog perf_log ("Matrix Assembly (Homogeneous elasticity dynamic)",MASTER_bPerfLog_assemble_fem);

  perf_log.push("Preamble");

  // Get a constant reference to the mesh object.
  const libMesh::MeshBase& mesh = es.get_mesh();

  // The dimension that we are running.
  const unsigned int dim = mesh.mesh_dimension();

  // - Set up physical properties system ------------------------------------
  libMesh::ExplicitSystem& physical_param_system = es.get_system<libMesh::ExplicitSystem>("PhysicalConstants");
  const unsigned int rho_var = physical_param_system.variable_number ("rho");
  const unsigned int young_var = physical_param_system.variable_number ("E");
  const unsigned int mu_var = physical_param_system.variable_number ("mu");

  const libMesh::DofMap& physical_dof_map = physical_param_system.get_dof_map();
  std::vector<libMesh::dof_id_type> physical_dof_indices_var;

  // The DoF and values of the physical system
  const libMesh::Elem*  phys_elem   = *(mesh.active_local_elements_begin());
  
  physical_dof_map.dof_indices(phys_elem, physical_dof_indices_var, rho_var);
  libMesh::Number localRho = physical_param_system.current_solution(physical_dof_indices_var[0]);
  
  physical_dof_map.dof_indices(phys_elem, physical_dof_indices_var, young_var);
  libMesh::Number localE = physical_param_system.current_solution(physical_dof_indices_var[0]);

  physical_dof_map.dof_indices(phys_elem, physical_dof_indices_var, mu_var);
  libMesh::Number localMu = physical_param_system.current_solution(physical_dof_indices_var[0]);

  // - Set up dynamic system ---------------------------------------------
  // Get a reference to our system.
  libMesh::NewmarkSystem& system = es.get_system<libMesh::NewmarkSystem>("Dynamic");

  const unsigned int n_components = 3;
  const unsigned int u_var = system.variable_number ("u");
  const unsigned int v_var = system.variable_number ("v");
  const unsigned int w_var = system.variable_number ("w");

  // A reference to the DofMap object for this system.  The DofMap
    // object handles the index translation from node and element numbers
    // to degree of freedom numbers.
  const libMesh::DofMap& dof_map = system.get_dof_map();

  // Get a constant reference to the Finite Element type
  libMesh::FEType fe_type = dof_map.variable_type(u_var);

  //**************************
  // Ajouts par rapport à la fonction d'assemblage statigue
  // à partir du second example dynamique donné par libmesh.

  // In here, we will add the element matrices to the
  // @e additional matrices "stiffness_mass" and "damping"
  // and the additional vector "force", not to the members
  // "matrix" and "rhs".  Therefore, get writable
  // references to them.
  libMesh::SparseMatrix<libMesh::Number> & stiffness = system.get_matrix("stiffness");
  libMesh::SparseMatrix<libMesh::Number> & damping   = system.get_matrix("damping");
  libMesh::SparseMatrix<libMesh::Number> & mass      = system.get_matrix("mass");
  
  // Some solver packages (PETSc) are especially picky about
  // allocating sparsity structure and truly assigning values
  // to this structure.  Namely, matrix additions, as performed
  // later, exhibit acceptable performance only for identical
  // sparsity structures.  Therefore, explicitly zero the
  // values in the collective matrix, so that matrix additions
  // encounter identical sparsity structures.
  libMesh::SparseMatrix<libMesh::Number> & matrix = *system.matrix;
  //libMesh::DenseMatrix<libMesh::Number> zero_matrix;
  //**************************

  // Set up pointers to FEBase's of dimension dim and FE type fe_type
  // -> 3D elements
  std::unique_ptr<libMesh::FEBase> fe (libMesh::FEBase::build(dim, fe_type));
  auto qrule_ptr = carl_build_qrule(dim, fe_type); libMesh::QBase& qrule = *qrule_ptr; // Gauss quadrature
  fe->attach_quadrature_rule (&qrule); // Tell the finite element object to use our quadrature rule.

  // -> Faces
  std::unique_ptr<libMesh::FEBase> fe_face (libMesh::FEBase::build(dim, fe_type));
  auto qface_ptr = carl_build_qrule(dim-1, fe_type); libMesh::QBase& qface = *qface_ptr;
  fe_face->attach_quadrature_rule (&qface);
  
  // Jacobian
  const std::vector<libMesh::Real>& JxW = fe->get_JxW(); // The element Jacobian * quadrature weight at each integration point.
  
  // The element shape functions evaluated at the quadrature points.
    const std::vector<std::vector<libMesh::Real> >& phi = fe->get_phi();

  // The element shape function gradients evaluated at the quadrature
    // points.
  const std::vector<std::vector<libMesh::RealGradient> >& dphi = fe->get_dphi();

  // Quadrature points
  const std::vector<libMesh::Point>& qp_points = fe->get_xyz();
  
  // Weights for the Arlequin method
  double weight_alpha = 1;

  // The element mass, damping and stiffness matrices
    // and the element contribution to the rhs.
    libMesh::DenseMatrix<libMesh::Number> Ke, Ce, Me;

  libMesh::DenseSubMatrix<libMesh::Number>
  Muu(Me), Muv(Me), Muw(Me),
  Mvu(Me), Mvv(Me), Mvw(Me),
  Mwu(Me), Mwv(Me), Mww(Me);

  libMesh::DenseSubMatrix<libMesh::Number>
  Kuu(Ke), Kuv(Ke), Kuw(Ke),
  Kvu(Ke), Kvv(Ke), Kvw(Ke),
  Kwu(Ke), Kwv(Ke), Kww(Ke);

  libMesh::DenseSubMatrix<libMesh::Number>
  Cuu(Ce), Cuv(Ce), Cuw(Ce),
  Cvu(Ce), Cvv(Ce), Cvw(Ce),
  Cwu(Ce), Cwv(Ce), Cww(Ce);

  std::vector<libMesh::dof_id_type> dof_indices;
  std::vector<libMesh::dof_id_type> dof_indices_u;
  std::vector<libMesh::dof_id_type> dof_indices_v;
  std::vector<libMesh::dof_id_type> dof_indices_w;

  libMesh::MeshBase::const_element_iterator el = mesh.active_local_elements_begin();
  const libMesh::MeshBase::const_element_iterator end_el = mesh.active_local_elements_end();

  perf_log.pop("Preamble");

  // For each element
  for ( ; el != end_el; ++el)
  {
    // Get its pointer
    const libMesh::Elem* elem = *el;
    // CArl-SSI: read the material of THIS element.  It used to be read once,
    // from the first local element, which is wrong for a heterogeneous mesh and,
    // in parallel, differs from rank to rank.
    physical_dof_map.dof_indices(elem, physical_dof_indices_var, young_var);
    localE = physical_param_system.current_solution(physical_dof_indices_var[0]);
    physical_dof_map.dof_indices(elem, physical_dof_indices_var, mu_var);
    localMu = physical_param_system.current_solution(physical_dof_indices_var[0]);
    physical_dof_map.dof_indices(elem, physical_dof_indices_var, rho_var);
    localRho = physical_param_system.current_solution(physical_dof_indices_var[0]);

    perf_log.push("Define DoF");
    // The total DoF indices, and those associated to each variable
    dof_map.dof_indices (elem, dof_indices);
    dof_map.dof_indices (elem, dof_indices_u, u_var);
    dof_map.dof_indices (elem, dof_indices_v, v_var);
    dof_map.dof_indices (elem, dof_indices_w, w_var);

    const unsigned int n_dofs   = dof_indices.size();
    const unsigned int n_u_dofs = dof_indices_u.size();
    const unsigned int n_v_dofs = dof_indices_v.size();
    const unsigned int n_w_dofs = dof_indices_w.size();

    perf_log.pop("Define DoF");
    
    // Restart the FE to the "geometry" of the element
    // -> Determines quadrature points, shape functions ...
    // !!! User can change the points to be used (can use other mesh's points
    //    instead of the quadrature points)
    fe->reinit (elem);

    perf_log.push("Matrix manipulations");
    Me.resize (n_dofs, n_dofs);
    Ke.resize (n_dofs, n_dofs);
    Ce.resize (n_dofs, n_dofs);

    Me.zero();
    Ke.zero();
    Ce.zero();
    
    // Set the positions of the sub-matrices
    // Mass matrix
    Muu.reposition (u_var*n_u_dofs, u_var*n_u_dofs, n_u_dofs, n_u_dofs);
    Muv.reposition (u_var*n_u_dofs, v_var*n_u_dofs, n_u_dofs, n_v_dofs);
    Muw.reposition (u_var*n_u_dofs, w_var*n_u_dofs, n_u_dofs, n_w_dofs);

    Mvu.reposition (v_var*n_u_dofs, u_var*n_u_dofs, n_v_dofs, n_u_dofs);
    Mvv.reposition (v_var*n_u_dofs, v_var*n_u_dofs, n_v_dofs, n_v_dofs);
    Mvw.reposition (v_var*n_u_dofs, w_var*n_u_dofs, n_v_dofs, n_w_dofs);

    Mwu.reposition (w_var*n_u_dofs, u_var*n_u_dofs, n_w_dofs, n_u_dofs);
    Mwv.reposition (w_var*n_u_dofs, v_var*n_u_dofs, n_w_dofs, n_v_dofs);
    Mww.reposition (w_var*n_u_dofs, w_var*n_u_dofs, n_w_dofs, n_w_dofs);

    // Rigidity matrix
    Kuu.reposition (u_var*n_u_dofs, u_var*n_u_dofs, n_u_dofs, n_u_dofs);
    Kuv.reposition (u_var*n_u_dofs, v_var*n_u_dofs, n_u_dofs, n_v_dofs);
    Kuw.reposition (u_var*n_u_dofs, w_var*n_u_dofs, n_u_dofs, n_w_dofs);

    Kvu.reposition (v_var*n_u_dofs, u_var*n_u_dofs, n_v_dofs, n_u_dofs);
    Kvv.reposition (v_var*n_u_dofs, v_var*n_u_dofs, n_v_dofs, n_v_dofs);
    Kvw.reposition (v_var*n_u_dofs, w_var*n_u_dofs, n_v_dofs, n_w_dofs);

    Kwu.reposition (w_var*n_u_dofs, u_var*n_u_dofs, n_w_dofs, n_u_dofs);
    Kwv.reposition (w_var*n_u_dofs, v_var*n_u_dofs, n_w_dofs, n_v_dofs);
    Kww.reposition (w_var*n_u_dofs, w_var*n_u_dofs, n_w_dofs, n_w_dofs);

    // Damping matrix
    /*
    Cuu.reposition (u_var*n_u_dofs, u_var*n_u_dofs, n_u_dofs, n_u_dofs);
    Cuv.reposition (u_var*n_u_dofs, v_var*n_u_dofs, n_u_dofs, n_v_dofs);
    Cuw.reposition (u_var*n_u_dofs, w_var*n_u_dofs, n_u_dofs, n_w_dofs);

    Cvu.reposition (v_var*n_u_dofs, u_var*n_u_dofs, n_v_dofs, n_u_dofs);
    Cvv.reposition (v_var*n_u_dofs, v_var*n_u_dofs, n_v_dofs, n_v_dofs);
    Cvw.reposition (v_var*n_u_dofs, w_var*n_u_dofs, n_v_dofs, n_w_dofs);

    Cwu.reposition (w_var*n_u_dofs, u_var*n_u_dofs, n_w_dofs, n_u_dofs);
    Cwv.reposition (w_var*n_u_dofs, v_var*n_u_dofs, n_w_dofs, n_v_dofs);
    Cww.reposition (w_var*n_u_dofs, w_var*n_u_dofs, n_w_dofs, n_w_dofs);
    */

    perf_log.push("Matrix manipulations");

    // For each quadrature point determinate the sub-matrices elements
    for (unsigned int qp=0; qp<qrule.n_points(); qp++)
    {
      perf_log.pop("Rigidity","Matrix element calculations");
      weight_alpha = weight_mask.get_alpha(carl_alpha_point(qp_points[qp], elem),system_type);

      // Mass matrix
      Update_SubM(Muu, qp, phi, dim, n_u_dofs, n_u_dofs, JxW, localRho*weight_alpha);
      Update_SubM(Mvv, qp, phi, dim, n_u_dofs, n_u_dofs, JxW, localRho*weight_alpha);
      Update_SubM(Mww, qp, phi, dim, n_u_dofs, n_u_dofs, JxW, localRho*weight_alpha);

      // Rigidity matrix
      Update_SubK_isotropic(Kuu, qp, 0, 0, dphi, n_components, n_u_dofs, JxW, localE, localMu, weight_alpha);
      Update_SubK_isotropic(Kuv, qp, 0, 1, dphi, n_components, n_u_dofs, JxW, localE, localMu, weight_alpha);
      Update_SubK_isotropic(Kuw, qp, 0, 2, dphi, n_components, n_u_dofs, JxW, localE, localMu, weight_alpha);

      Update_SubK_isotropic(Kvu, qp, 1, 0, dphi, n_components, n_u_dofs, JxW, localE, localMu, weight_alpha);
      Update_SubK_isotropic(Kvv, qp, 1, 1, dphi, n_components, n_u_dofs, JxW, localE, localMu, weight_alpha);
      Update_SubK_isotropic(Kvw, qp, 1, 2, dphi, n_components, n_u_dofs, JxW, localE, localMu, weight_alpha);

      Update_SubK_isotropic(Kwu, qp, 2, 0, dphi, n_components, n_u_dofs, JxW, localE, localMu, weight_alpha);
      Update_SubK_isotropic(Kwv, qp, 2, 1, dphi, n_components, n_u_dofs, JxW, localE, localMu, weight_alpha);
      Update_SubK_isotropic(Kww, qp, 2, 2, dphi, n_components, n_u_dofs, JxW, localE, localMu, weight_alpha);

      // Damping matrix
      /*
      Update_SubC(Cuu, qp, phi, n_u_dofs, JxW, 0, weight_alpha);
      Update_SubC(Cuv, qp, phi, n_u_dofs, JxW, 0, weight_alpha);
      Update_SubC(Cuw, qp, phi, n_u_dofs, JxW, 0, weight_alpha);
      
      Update_SubC(Cvu, qp, phi, n_u_dofs, JxW, 0, weight_alpha);
      Update_SubC(Cvv, qp, phi, n_u_dofs, JxW, 0, weight_alpha);
      Update_SubC(Cvw, qp, phi, n_u_dofs, JxW, 0, weight_alpha);
      
      Update_SubC(Cwu, qp, phi, n_u_dofs, JxW, 0, weight_alpha);
      Update_SubC(Cwv, qp, phi, n_u_dofs, JxW, 0, weight_alpha);
      Update_SubC(Cww, qp, phi, n_u_dofs, JxW, 0, weight_alpha);
      */
    
      perf_log.pop("Rigidity","Matrix element calculations");
    }
    
    // Apply constraints
    perf_log.push("Constraints","Matrix element calculations");
    dof_map.constrain_element_matrix(Me, dof_indices);
    dof_map.constrain_element_matrix(Ke, dof_indices);
    dof_map.constrain_element_matrix(Ce, dof_indices);
    perf_log.pop("Constraints","Matrix element calculations");

    perf_log.push("Adding elements");
    //system.matrix->add_matrix (Me, dof_indices);
    //system.matrix->add_matrix (Ke, dof_indices);
    //system.matrix->add_matrix (Ce, dof_indices);
    mass.add_matrix        (Me, dof_indices);
    damping.add_matrix     (Ce, dof_indices);
        stiffness.add_matrix   (Ke, dof_indices);
        perf_log.pop("Adding elements");
    
  }

  //system.matrix->close();
  mass.close();
  damping.close();
  stiffness.close();

}

/* Local Variables:                                                        */
/* mode: c                                                                 */
/* show-trailing-whitespace: t                                             */
/* coding: utf-8                                                           */
/* c-file-style: "stroustrup"                                              */
/* End:                                                                    */
/* vim: set sw=2 ts=2 et tw=80 smartindent :                               */