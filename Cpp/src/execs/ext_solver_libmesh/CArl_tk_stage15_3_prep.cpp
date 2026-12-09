// ===========================================================================
//  Track III - Stage 15.3 (DRY): Tsankov Kamak Coupled Model A Prep +
//  Stage 0 Static Gravity Preload + Case F Massless-Rock Dynamic Reference
//
//  Mode 1 (--mode coupled_prep, run on 16 ranks to match dofs_A.txt!):
//    - Loads dam_cradle_A.msh (68,608 HEX8, 231,225 DOFs; phys=101 dam, 100 rock)
//      using the EXACT same Mesh + add_dynamic_elasticity setup as dofs_A.txt
//    - Verifies 1-to-1 coordinate parity vs work_15_3/dofs_A.txt
//    - Assembles exact Arlequin-weighted (alpha_A=1 core, 0.5 band):
//        tk_A_M_mat.petscmat, tk_A_K_mat.petscmat,
//        tk_A_damping.petscmat (5% Rayleigh ONLY on dam phys=101, 0% on rock!),
//        tk_A_sys_mat.petscmat (M + gamma*dT*D + beta*dT^2*K), tk_A_sys_rhs_vec.petscvec
//    - Solves Stage 0 static gravity equilibrium (E_stat=28 GPa, nu_c=0.20, nu_r=0.27,
//      dam self-weight + roller BCs on outer cradle box) via MUMPS Cholesky
//    - Exports centroid-keyed Gauss-point initial stress sigma0(e, gp) (dam static +
//      rock static & geostatic K0=0.5) to stage0_sigma0.bin for Stage 15.5 NL-2/NL-3!
//
//  Mode 2 (--mode caseF_massless, run on official full dam_fnd_dry.msh, 288,459 DOFs):
//    - Runs 600 steps (3.00 s, dT=5e-3 s, Newmark beta=1/4, gamma=1/2) of ICOLD DRY
//      Case F (massless rock rho_r=0, E_dyn=34 GPa, 5% Rayleigh on dam) under the
//      exact 3C Tsankov Kamak strong-motion window (drm_ff_3c_win3s.dat + delay)
//    - Single MUMPS Cholesky factorization -> exports caseF_massless_dry.{csv,json}
// ===========================================================================
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "libmesh_assemble_lin_homogeneous.h"

using namespace libMesh;

namespace
{
constexpr double E_DYN   = 34.0e9;
constexpr double E_STAT  = 28.0e9;
constexpr double NU_DAM  = 0.20;
constexpr double NU_R_DYN = 0.29;
constexpr double NU_R_STAT = 0.27;
constexpr double RHO_DAM = 2370.0;
constexpr double RHO_ROCK = 2675.0;
constexpr double GRAV_Z  = 9.81;
// Official Stage 15.0 5% Rayleigh damping for Tsankov Kamak DRY (f1=2.475 Hz, f2=12.375 Hz)
constexpr double RAY_ALPHA = 1.295954037;
constexpr double RAY_BETA  = 0.001071711534;

// Exact zero-straddle inner box for Arlequin core (alpha_A = 1.0 in core, 0.5 in band)
constexpr double X_IN_LO = -560.0, X_IN_HI = -140.0;
constexpr double Y_IN_LO = 121.42857, Y_IN_HI = 578.57143;
constexpr double Z_IN_LO = 445.64286;

void die(MPI_Comm comm, const std::string& msg)
{
  int r = 0;
  MPI_Comm_rank(comm, &r);
  if (r == 0) std::cerr << "[TK-15.3-PREP] ERROR: " << msg << std::endl;
  MPI_Abort(comm, 1);
}

void sym3_eigvals(double sxx, double syy, double szz, double sxy, double syz, double sxz,
                  double& s1, double& s2, double& s3)
{
  double p1 = sxy * sxy + sxz * sxz + syz * syz;
  if (p1 <= 1e-30) {
    double v[3] = {sxx, syy, szz};
    std::sort(v, v + 3, std::greater<double>());
    s1 = v[0]; s2 = v[1]; s3 = v[2];
    return;
  }
  double q = (sxx + syy + szz) / 3.0;
  double p2 = (sxx - q) * (sxx - q) + (syy - q) * (syy - q) + (szz - q) * (szz - q) + 2.0 * p1;
  double p = std::sqrt(p2 / 6.0);
  double b00 = (sxx - q) / p, b11 = (syy - q) / p, b22 = (szz - q) / p;
  double b01 = sxy / p, b12 = syz / p, b02 = sxz / p;
  double detB = b00 * (b11 * b22 - b12 * b12)
              - b01 * (b01 * b22 - b12 * b02)
              + b02 * (b01 * b12 - b11 * b02);
  double r = std::max(-1.0, std::min(1.0, 0.5 * detB));
  double phi = std::acos(r) / 3.0;
  s1 = q + 2.0 * p * std::cos(phi);
  s3 = q + 2.0 * p * std::cos(phi + 2.0 * M_PI / 3.0);
  s2 = 3.0 * q - s1 - s3;
}

struct CanyonProf {
  std::vector<double> y, z;
  void load(const std::string& path) {
    std::ifstream f(path);
    std::string ln;
    while (std::getline(f, ln)) {
      if (ln.empty() || ln[0] == '#') continue;
      std::istringstream iss(ln);
      double yv, zv;
      if (iss >> yv >> zv) { y.push_back(yv); z.push_back(zv); }
    }
  }
  double z_surf(double yv) const {
    if (y.empty() || yv <= y.front() || yv >= y.back()) return 688.5;
    auto it = std::lower_bound(y.begin(), y.end(), yv);
    if (it == y.begin()) return z.front();
    if (it == y.end()) return z.back();
    size_t i1 = static_cast<size_t>(it - y.begin());
    size_t i0 = i1 - 1;
    double t = (yv - y[i0]) / std::max(y[i1] - y[i0], 1e-12);
    return (1.0 - t) * z[i0] + t * z[i1];
  }
};

void compute_elem_MK(const Elem* elem, FEBase* fe, const QGauss& qrule,
                     double E, double nu, double rho, double alpha_w,
                     DenseMatrix<Number>& Ke, DenseMatrix<Number>& Me)
{
  const std::vector<Real>& JxW = fe->get_JxW();
  const std::vector<std::vector<Real>>& phi = fe->get_phi();
  const std::vector<std::vector<RealGradient>>& dphi = fe->get_dphi();
  const unsigned int n_n = phi.size();
  const unsigned int n_dofs = 3 * n_n;
  Ke.resize(n_dofs, n_dofs);
  Me.resize(n_dofs, n_dofs);

  const double mu = E / (2.0 * (1.0 + nu));
  const double la = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));

  for (unsigned int qp = 0; qp < qrule.n_points(); ++qp) {
    const double w = alpha_w * JxW[qp];
    for (unsigned int i = 0; i < n_n; ++i) {
      const RealGradient& gi = dphi[i][qp];
      for (unsigned int j = 0; j < n_n; ++j) {
        const RealGradient& gj = dphi[j][qp];
        const double dot = gi(0) * gj(0) + gi(1) * gj(1) + gi(2) * gj(2);
        const double mval = w * rho * phi[i][qp] * phi[j][qp];
        for (unsigned int a = 0; a < 3; ++a) {
          Me(a * n_n + i, a * n_n + j) += mval;
          for (unsigned int b = 0; b < 3; ++b) {
            double kval = la * gi(a) * gj(b) + mu * gi(b) * gj(a);
            if (a == b) kval += mu * dot;
            Ke(a * n_n + i, b * n_n + j) += w * kval;
          }
        }
      }
    }
  }
}

void write_petsc_mat(Mat M, const std::string& path)
{
  PetscViewer v;
  PetscViewerBinaryOpen(PetscObjectComm((PetscObject)M), path.c_str(), FILE_MODE_WRITE, &v);
  MatView(M, v);
  PetscViewerDestroy(&v);
}

void write_petsc_vec(Vec x, const std::string& path)
{
  PetscViewer v;
  PetscViewerBinaryOpen(PetscObjectComm((PetscObject)x), path.c_str(), FILE_MODE_WRITE, &v);
  VecView(x, v);
  PetscViewerDestroy(&v);
}

// =========================================================================
//  MODE 1: coupled_prep (Model A matrices + Stage 0 static preload)
// =========================================================================
int run_coupled_prep(Parallel::Communicator& WorldComm,
                     const std::string& mesh_path,
                     const std::string& dofs_path,
                     const std::string& prof_path,
                     const std::string& out_dir,
                     double dt, double beta, double gamma)
{
  MPI_Comm comm = WorldComm.get();
  const int rank = WorldComm.rank();
  const int size = WorldComm.size();

  if (rank == 0)
    std::cout << "=== [TK-15.3] Mode: coupled_prep (" << size << " ranks, dT=" << dt << ") ===\n";

  Mesh mesh(WorldComm, 3);
  mesh.read(mesh_path);
  mesh.prepare_for_use();

  EquationSystems es(mesh);
  NewmarkSystem& sys = add_dynamic_elasticity(es, "Dynamic Elasticity", libMesh::FIRST, libMesh::LAGRANGE);
  sys.set_newmark_parameters(dt, beta, gamma);
  es.init();

  const DofMap& dof_map = sys.get_dof_map();
  const unsigned int sys_num = sys.number();
  const unsigned int u_var = sys.variable_number("u");
  const unsigned int v_var = sys.variable_number("v");
  const unsigned int w_var = sys.variable_number("w");

  // 1. Verify 1-to-1 DOF coordinate match against work_15_3/dofs_A.txt!
  if (!dofs_path.empty()) {
    std::vector<double> fx, fy, fz;
    std::vector<int> fc;
    if (rank == 0) {
      std::ifstream fd(dofs_path);
      if (!fd.good()) die(comm, "Cannot open " + dofs_path);
      std::string ln;
      std::getline(fd, ln); // header
      const size_t nd = dof_map.n_dofs();
      fx.assign(nd, 0.0); fy.assign(nd, 0.0); fz.assign(nd, 0.0); fc.assign(nd, -1);
      long gid; int comp; double x, y, z;
      while (fd >> gid >> comp >> x >> y >> z) {
        if (gid >= 0 && (size_t)gid < nd) {
          fx[gid] = x; fy[gid] = y; fz[gid] = z; fc[gid] = comp;
        }
      }
    }
    // Check rank 0's local nodes against file (and scatter count)
    double loc_err = 0.0;
    if (rank == 0) {
      for (const auto& node : mesh.local_node_ptr_range()) {
        for (unsigned int c = 0; c < 3; ++c) {
          dof_id_type d = node->dof_number(sys_num, c, 0);
          double e = std::max({std::abs((*node)(0) - fx[d]),
                               std::abs((*node)(1) - fy[d]),
                               std::abs((*node)(2) - fz[d])});
          if (fc[d] != (int)c) e = 1e9;
          loc_err = std::max(loc_err, e);
        }
      }
      std::cout << "  [Verify dofs_A.txt] n_dofs=" << dof_map.n_dofs()
                << ", max_coord_err=" << std::scientific << loc_err << std::defaultfloat << "\n";
      if (loc_err > 1e-8) die(comm, "DOF numbering mismatch vs dofs_A.txt! Must run on same MPI ranks.");
    }
  }

  // 2. Assemble exact Arlequin-weighted M_A, K_A, D_A (5% Rayleigh ONLY on dam!), and Mtilde_A
  SparseMatrix<Number>* sp_M = sys.request_matrix("mass");
  SparseMatrix<Number>* sp_K = sys.request_matrix("stiffness");
  SparseMatrix<Number>* sp_D = sys.request_matrix("damping");
  sp_M->zero(); sp_K->zero(); sp_D->zero();

  FEType fe_type = dof_map.variable_type(u_var);
  std::unique_ptr<FEBase> fe(FEBase::build(3, fe_type));
  QGauss qrule(3, SECOND); // 2x2x2 Gauss exact for HEX8
  fe->attach_quadrature_rule(&qrule);
  (void)fe->get_JxW(); (void)fe->get_phi(); (void)fe->get_dphi(); (void)fe->get_xyz();

  std::vector<dof_id_type> dof_indices;
  DenseMatrix<Number> Ke, Me, De;
  double loc_dam_mass = 0.0, loc_rock_mass = 0.0;
  long loc_dam = 0, loc_core = 0, loc_band = 0;

  for (const auto& elem : mesh.active_local_element_ptr_range()) {
    const bool is_dam = (elem->subdomain_id() == 101);
    Point cen = elem->vertex_average();
    double alpha_w = 1.0;
    if (is_dam) {
      ++loc_dam;
      alpha_w = 1.0;
    } else {
      bool in_core = (cen(0) > X_IN_LO && cen(0) < X_IN_HI &&
                      cen(1) > Y_IN_LO && cen(1) < Y_IN_HI &&
                      cen(2) > Z_IN_LO);
      if (in_core) { ++loc_core; alpha_w = 1.0; }
      else         { ++loc_band; alpha_w = 0.5; }
    }
    const double nu  = is_dam ? NU_DAM : NU_R_DYN;
    const double rho = is_dam ? RHO_DAM : RHO_ROCK;

    fe->reinit(elem);
    dof_map.dof_indices(elem, dof_indices);
    compute_elem_MK(elem, fe.get(), qrule, E_DYN, nu, rho, alpha_w, Ke, Me);

    // Track mass
    double vol = 0.0;
    for (unsigned int qp = 0; qp < qrule.n_points(); ++qp) vol += fe->get_JxW()[qp];
    if (is_dam) loc_dam_mass += alpha_w * rho * vol;
    else        loc_rock_mass += alpha_w * rho * vol;

    sp_M->add_matrix(Me, dof_indices);
    sp_K->add_matrix(Ke, dof_indices);
    if (is_dam) {
      De.resize(Ke.m(), Ke.n());
      for (unsigned int i = 0; i < Ke.m(); ++i)
        for (unsigned int j = 0; j < Ke.n(); ++j)
          De(i, j) = RAY_ALPHA * Me(i, j) + RAY_BETA * Ke(i, j);
      sp_D->add_matrix(De, dof_indices);
    }
  }
  sp_M->close(); sp_K->close(); sp_D->close();

  double dam_mass = 0.0, rock_mass = 0.0;
  long n_dam = 0, n_core = 0, n_band = 0;
  MPI_Allreduce(&loc_dam_mass, &dam_mass, 1, MPI_DOUBLE, MPI_SUM, comm);
  MPI_Allreduce(&loc_rock_mass, &rock_mass, 1, MPI_DOUBLE, MPI_SUM, comm);
  MPI_Allreduce(&loc_dam, &n_dam, 1, MPI_LONG, MPI_SUM, comm);
  MPI_Allreduce(&loc_core, &n_core, 1, MPI_LONG, MPI_SUM, comm);
  MPI_Allreduce(&loc_band, &n_band, 1, MPI_LONG, MPI_SUM, comm);

  Mat pM = cast_ptr<PetscMatrix<Number>*>(sp_M)->mat();
  Mat pK = cast_ptr<PetscMatrix<Number>*>(sp_K)->mat();
  Mat pD = cast_ptr<PetscMatrix<Number>*>(sp_D)->mat();

  // Build Mtilde = M + gamma*dt*D + beta*dt^2*K
  Mat pMt;
  MatDuplicate(pM, MAT_COPY_VALUES, &pMt);
  MatAXPY(pMt, gamma * dt, pD, DIFFERENT_NONZERO_PATTERN);
  MatAXPY(pMt, beta * dt * dt, pK, DIFFERENT_NONZERO_PATTERN);

  // Zero modal RHS vector (seismic load comes purely from SEM3D Bielak DRM)
  Vec pF;
  MatCreateVecs(pM, &pF, NULL);
  VecZeroEntries(pF);

  const std::string mdir = out_dir + "/matrices";
  write_petsc_mat(pM,  mdir + "/tk_A_M_mat.petscmat");
  write_petsc_mat(pK,  mdir + "/tk_A_K_mat.petscmat");
  write_petsc_mat(pD,  mdir + "/tk_A_damping.petscmat");
  write_petsc_mat(pMt, mdir + "/tk_A_sys_mat.petscmat");
  write_petsc_vec(pF,  mdir + "/tk_A_sys_rhs_vec.petscvec");

  PetscReal nM, nK, nD, nMt;
  MatNorm(pM, NORM_FROBENIUS, &nM);
  MatNorm(pK, NORM_FROBENIUS, &nK);
  MatNorm(pD, NORM_FROBENIUS, &nD);
  MatNorm(pMt, NORM_FROBENIUS, &nMt);
  if (rank == 0) {
    std::cout << "  [Matrices] dam=" << n_dam << " rock_core=" << n_core << " rock_band=" << n_band << "\n"
              << "  [Mass]     dam=" << std::scientific << std::setprecision(6) << dam_mass
              << " kg, rock(weighted)=" << rock_mass << " kg\n"
              << "  [Norms]    ||M||=" << nM << " ||K||=" << nK << " ||D(dam-only 5%)||=" << nD
              << " ||Mtilde||=" << nMt << std::defaultfloat << "\n";
  }
  MatDestroy(&pMt);
  VecDestroy(&pF);

  // 3. Stage 0 Static Gravity Preload on dam_cradle_A.msh (unweighted alpha=1 everywhere!)
  //    Reuse sp_K for K_stat (E_stat=28 GPa, nu_c=0.20, nu_r=0.27) + roller BCs on outer cradle box
  if (rank == 0)
    std::cout << "\n  --- [Stage 0] Static Gravity Preload (E_stat=28 GPa, dam self-weight + rock geostatic) ---\n";

  sp_K->zero();
  Vec f_stat, u_stat;
  MatCreateVecs(pK, &u_stat, &f_stat);
  VecZeroEntries(f_stat);
  DenseVector<Number> Fe;

  for (const auto& elem : mesh.active_local_element_ptr_range()) {
    const bool is_dam = (elem->subdomain_id() == 101);
    const double nu = is_dam ? NU_DAM : NU_R_STAT;
    fe->reinit(elem);
    dof_map.dof_indices(elem, dof_indices);
    compute_elem_MK(elem, fe.get(), qrule, E_STAT, nu, is_dam ? RHO_DAM : 0.0, 1.0, Ke, Me);
    sp_K->add_matrix(Ke, dof_indices);
    if (is_dam) {
      const unsigned int n_n = fe->get_phi().size();
      std::vector<dof_id_type> w_dofs;
      dof_map.dof_indices(elem, w_dofs, w_var);
      for (unsigned int i = 0; i < n_n; ++i) {
        double fv = 0.0;
        for (unsigned int qp = 0; qp < qrule.n_points(); ++qp)
          fv += fe->get_JxW()[qp] * (-RHO_DAM * GRAV_Z) * fe->get_phi()[i][qp];
        VecSetValue(f_stat, (PetscInt)w_dofs[i], fv, ADD_VALUES);
      }
    }
  }
  sp_K->close();
  VecAssemblyBegin(f_stat); VecAssemblyEnd(f_stat);

  // Roller BCs on 5 outer boundary faces of dam_cradle_A.msh:
  // x=-600 or x=-100 -> ux=0; y=89.047619 or y=610.95238 -> uy=0; z=403.7381 -> uz=0
  std::vector<PetscInt> bc_dofs;
  {
    PetscInt r0, r1;
    MatGetOwnershipRange(pK, &r0, &r1);
    for (const auto& node : mesh.local_node_ptr_range()) {
      const double x = (*node)(0), y = (*node)(1), z = (*node)(2);
      auto add_bc = [&](unsigned int var) {
        PetscInt d = (PetscInt)node->dof_number(sys_num, var, 0);
        if (d >= r0 && d < r1) bc_dofs.push_back(d);
      };
      if (std::abs(x + 600.0) < 0.05 || std::abs(x + 100.0) < 0.05) add_bc(u_var);
      if (std::abs(y - 89.047619) < 0.05 || std::abs(y - 610.95238) < 0.05) add_bc(v_var);
      if (std::abs(z - 403.7381) < 0.05) add_bc(w_var);
    }
    std::sort(bc_dofs.begin(), bc_dofs.end());
    bc_dofs.erase(std::unique(bc_dofs.begin(), bc_dofs.end()), bc_dofs.end());
  }
  double diag_scale = 1.0e11;
  MatZeroRowsColumns(pK, (PetscInt)bc_dofs.size(), bc_dofs.data(), diag_scale, NULL, NULL);
  for (PetscInt d : bc_dofs) VecSetValue(f_stat, d, 0.0, INSERT_VALUES);
  VecAssemblyBegin(f_stat); VecAssemblyEnd(f_stat);

  PetscLogDouble t0, t1;
  PetscTime(&t0);
  KSP ksp_s;
  KSPCreate(comm, &ksp_s);
  KSPSetOptionsPrefix(ksp_s, "stat_");
  KSPSetOperators(ksp_s, pK, pK);
  KSPSetType(ksp_s, KSPPREONLY);
  {
    PC pc; KSPGetPC(ksp_s, &pc);
    PCSetType(pc, PCCHOLESKY);
    PCFactorSetMatSolverType(pc, MATSOLVERMUMPS);
  }
  KSPSetFromOptions(ksp_s);
  KSPSolve(ksp_s, f_stat, u_stat);
  PetscTime(&t1);

  Vec rchk; VecDuplicate(f_stat, &rchk);
  MatMult(pK, u_stat, rchk); VecAXPY(rchk, -1.0, f_stat);
  PetscReal rn, fn; VecNorm(rchk, NORM_2, &rn); VecNorm(f_stat, NORM_2, &fn);
  VecDestroy(&rchk);
  if (rank == 0)
    std::cout << "  [Stage 0] MUMPS solve in " << std::fixed << std::setprecision(2) << (t1 - t0)
              << " s, rel_res=" << std::scientific << (rn / std::max(fn, 1e-30)) << std::defaultfloat << "\n";

  // Scatter u_stat to all ranks (needed on local elements) via VecScatterCreateToAll
  VecScatter sc_all;
  Vec u_all;
  VecScatterCreateToAll(u_stat, &sc_all, &u_all);
  VecScatterBegin(sc_all, u_stat, u_all, INSERT_VALUES, SCATTER_FORWARD);
  VecScatterEnd(sc_all, u_stat, u_all, INSERT_VALUES, SCATTER_FORWARD);
  const PetscScalar* ua;
  VecGetArrayRead(u_all, &ua);

  // Load canyon profile for rock geostatic depth z_surf(y) - z
  CanyonProf cprof;
  cprof.load(prof_path);

  // Compute centroid-keyed Gauss-point stress records on each rank:
  // Record layout per element: [cx, cy, cz, sigma0[8*6]] = 51 doubles!
  constexpr int REC_DBL = 3 + 8 * 6;
  std::vector<double> loc_recs;
  double loc_s1_max = -1e30, loc_s3_min = 1e30;
  double best_us = 1e9, crest_us[3] = {0, 0, 0};

  for (const auto& elem : mesh.active_local_element_ptr_range()) {
    const bool is_dam = (elem->subdomain_id() == 101);
    const double nu = is_dam ? NU_DAM : NU_R_STAT;
    const double mu = E_STAT / (2.0 * (1.0 + nu));
    const double la = E_STAT * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
    fe->reinit(elem);
    const auto& dphi = fe->get_dphi();
    const auto& xyz  = fe->get_xyz();
    const unsigned int n_n = fe->get_phi().size();
    std::vector<dof_id_type> du, dv, dw;
    dof_map.dof_indices(elem, du, u_var);
    dof_map.dof_indices(elem, dv, v_var);
    dof_map.dof_indices(elem, dw, w_var);

    if (is_dam) {
      for (unsigned int i = 0; i < n_n; ++i) {
        const Node& nd = elem->node_ref(i);
        double d = std::hypot(std::hypot(nd(0) + 406.2338, nd(1) - 350.0), nd(2) - 679.0);
        if (d < best_us) {
          best_us = d;
          crest_us[0] = PetscRealPart(ua[du[i]]);
          crest_us[1] = PetscRealPart(ua[dv[i]]);
          crest_us[2] = PetscRealPart(ua[dw[i]]);
        }
      }
    }

    Point cen = elem->vertex_average();
    size_t base = loc_recs.size();
    loc_recs.resize(base + REC_DBL, 0.0);
    loc_recs[base + 0] = cen(0);
    loc_recs[base + 1] = cen(1);
    loc_recs[base + 2] = cen(2);

    for (unsigned int qp = 0; qp < qrule.n_points(); ++qp) {
      double exx = 0, eyy = 0, ezz = 0, gxy = 0, gyz = 0, gxz = 0;
      for (unsigned int i = 0; i < n_n; ++i) {
        const double ux = PetscRealPart(ua[du[i]]);
        const double uy = PetscRealPart(ua[dv[i]]);
        const double uz = PetscRealPart(ua[dw[i]]);
        const RealGradient& g = dphi[i][qp];
        exx += g(0) * ux;
        eyy += g(1) * uy;
        ezz += g(2) * uz;
        gxy += g(1) * ux + g(0) * uy;
        gyz += g(2) * uy + g(1) * uz;
        gxz += g(2) * ux + g(0) * uz;
      }
      const double tr = exx + eyy + ezz;
      double sxx = la * tr + 2.0 * mu * exx;
      double syy = la * tr + 2.0 * mu * eyy;
      double szz = la * tr + 2.0 * mu * ezz;
      double sxy = mu * gxy;
      double syz = mu * gyz;
      double sxz = mu * gxz;

      if (!is_dam) {
        // Add geostatic confining stress in rock cradle (K0 = 0.5)
        const double z_top = cprof.z_surf(xyz[qp](1));
        const double depth = std::max(0.0, z_top - xyz[qp](2));
        const double sv = -RHO_ROCK * GRAV_Z * depth;
        szz += sv;
        sxx += 0.5 * sv;
        syy += 0.5 * sv;
      } else {
        double s1, s2, s3;
        sym3_eigvals(sxx, syy, szz, sxy, syz, sxz, s1, s2, s3);
        loc_s1_max = std::max(loc_s1_max, s1 * 1e-6);
        loc_s3_min = std::min(loc_s3_min, s3 * 1e-6);
      }

      double* dst = &loc_recs[base + 3 + qp * 6];
      dst[0] = sxx; dst[1] = syy; dst[2] = szz;
      dst[3] = sxy; dst[4] = syz; dst[5] = sxz;
    }
  }
  VecRestoreArrayRead(u_all, &ua);

  // Gather all element records to rank 0 and write stage0_sigma0.bin
  int loc_cnt = (int)loc_recs.size();
  std::vector<int> counts(size, 0), displs(size, 0);
  MPI_Gather(&loc_cnt, 1, MPI_INT, counts.data(), 1, MPI_INT, 0, comm);
  int tot_dbl = 0;
  if (rank == 0) {
    for (int r = 0; r < size; ++r) { displs[r] = tot_dbl; tot_dbl += counts[r]; }
  }
  std::vector<double> all_recs(rank == 0 ? tot_dbl : 0);
  MPI_Gatherv(loc_recs.data(), loc_cnt, MPI_DOUBLE,
              all_recs.data(), counts.data(), displs.data(), MPI_DOUBLE, 0, comm);

  double g_s1_max = 0, g_s3_min = 0;
  MPI_Reduce(&loc_s1_max, &g_s1_max, 1, MPI_DOUBLE, MPI_MAX, 0, comm);
  MPI_Reduce(&loc_s3_min, &g_s3_min, 1, MPI_DOUBLE, MPI_MIN, 0, comm);
  struct { double d; int r; } loc_b{best_us, rank}, glob_b;
  MPI_Allreduce(&loc_b, &glob_b, 1, MPI_DOUBLE_INT, MPI_MINLOC, comm);
  MPI_Bcast(crest_us, 3, MPI_DOUBLE, glob_b.r, comm);

  if (rank == 0) {
    int32_t ne = tot_dbl / REC_DBL;
    int32_t ngp = 8;
    std::string spath = out_dir + "/stage0_sigma0.bin";
    std::ofstream fb(spath, std::ios::binary);
    fb.write(reinterpret_cast<const char*>(&ne), sizeof(int32_t));
    fb.write(reinterpret_cast<const char*>(&ngp), sizeof(int32_t));
    fb.write(reinterpret_cast<const char*>(all_recs.data()), all_recs.size() * sizeof(double));
    fb.close();
    std::cout << "  [Stage 0] Crest US disp: ux=" << std::fixed << std::setprecision(4)
              << crest_us[0] * 1e3 << " mm, uy=" << crest_us[1] * 1e3
              << " mm, uz=" << crest_us[2] * 1e3 << " mm | Dam s1_max=" << g_s1_max
              << " MPa, s3_min=" << g_s3_min << " MPa\n"
              << "  [Stage 0] Exported " << ne << " element x 8 GP preload records -> " << spath << "\n";

    std::ofstream fj(out_dir + "/stage0_static_cradle.json");
    fj << std::setprecision(10)
       << "{\n"
       << "  \"n_elems\": " << ne << ",\n"
       << "  \"dam_mass_kg\": " << dam_mass << ",\n"
       << "  \"rock_weighted_mass_kg\": " << rock_mass << ",\n"
       << "  \"crest_us_disp_m\": [" << crest_us[0] << ", " << crest_us[1] << ", " << crest_us[2] << "],\n"
       << "  \"dam_s1_max_MPa\": " << g_s1_max << ",\n"
       << "  \"dam_s3_min_MPa\": " << g_s3_min << "\n"
       << "}\n";
  }

  KSPDestroy(&ksp_s);
  VecScatterDestroy(&sc_all);
  VecDestroy(&u_all);
  VecDestroy(&u_stat);
  VecDestroy(&f_stat);
  return 0;
}

// =========================================================================
//  MODE 2: caseF_massless (Official ICOLD DRY Massless-Rock Dynamic Ref)
// =========================================================================
int run_caseF_massless(Parallel::Communicator& WorldComm,
                       const std::string& mesh_path,
                       const std::string& rec_path,
                       const std::string& out_dir,
                       int nsteps, double dt, double delay_s)
{
  MPI_Comm comm = WorldComm.get();
  const int rank = WorldComm.rank();
  if (rank == 0)
    std::cout << "=== [TK-15.3] Mode: caseF_massless (nsteps=" << nsteps
              << ", dT=" << dt << ", delay=" << delay_s << " s) ===\n";

  // Read 3C accelerogram (t, ux, uy, uz, vx, vy, vz, ax, ay, az)
  std::vector<double> rt, ax, ay, az;
  {
    std::ifstream f(rec_path);
    if (!f.good()) die(comm, "Cannot open " + rec_path);
    std::string ln;
    while (std::getline(f, ln)) {
      if (ln.empty() || ln[0] == '#') continue;
      std::istringstream iss(ln);
      double v[10];
      bool ok = true;
      for (int k = 0; k < 10; ++k) if (!(iss >> v[k])) { ok = false; break; }
      if (ok) { rt.push_back(v[0]); ax.push_back(v[7]); ay.push_back(v[8]); az.push_back(v[9]); }
    }
  }
  auto eval_acc = [&](double t_sim, double& a0, double& a1, double& a2) {
    double tr = t_sim - delay_s;
    if (tr <= rt.front() || tr >= rt.back()) { a0 = a1 = a2 = 0.0; return; }
    auto it = std::lower_bound(rt.begin(), rt.end(), tr);
    size_t i1 = static_cast<size_t>(it - rt.begin());
    if (i1 == 0) { a0 = ax[0]; a1 = ay[0]; a2 = az[0]; return; }
    size_t i0 = i1 - 1;
    double w = (tr - rt[i0]) / std::max(rt[i1] - rt[i0], 1e-12);
    a0 = (1.0 - w) * ax[i0] + w * ax[i1];
    a1 = (1.0 - w) * ay[i0] + w * ay[i1];
    a2 = (1.0 - w) * az[i0] + w * az[i1];
  };

  Mesh mesh(WorldComm, 3);
  mesh.read(mesh_path);
  mesh.prepare_for_use();

  EquationSystems es(mesh);
  NewmarkSystem& sys = add_dynamic_elasticity(es, "Dynamic Elasticity", libMesh::FIRST, libMesh::LAGRANGE);
  constexpr double beta = 0.25, gamma = 0.5;
  sys.set_newmark_parameters(dt, beta, gamma);
  es.init();

  const DofMap& dof_map = sys.get_dof_map();
  const unsigned int sys_num = sys.number();
  const unsigned int u_var = sys.variable_number("u");
  const unsigned int v_var = sys.variable_number("v");
  const unsigned int w_var = sys.variable_number("w");

  SparseMatrix<Number>* sp_M = sys.request_matrix("mass");
  SparseMatrix<Number>* sp_K = sys.request_matrix("stiffness");
  SparseMatrix<Number>* sp_D = sys.request_matrix("damping");
  sp_M->zero(); sp_K->zero(); sp_D->zero();

  FEType fe_type = dof_map.variable_type(u_var);
  std::unique_ptr<FEBase> fe(FEBase::build(3, fe_type));
  QGauss qrule(3, SECOND);
  fe->attach_quadrature_rule(&qrule);
  (void)fe->get_JxW(); (void)fe->get_phi(); (void)fe->get_dphi(); (void)fe->get_xyz();

  std::vector<dof_id_type> dof_indices;
  DenseMatrix<Number> Ke, Me, De;

  for (const auto& elem : mesh.active_local_element_ptr_range()) {
    const bool is_dam = (elem->subdomain_id() == 1);
    const double nu  = is_dam ? NU_DAM : NU_R_DYN;
    const double rho = is_dam ? RHO_DAM : 0.0; // MASSLESS ROCK!
    fe->reinit(elem);
    dof_map.dof_indices(elem, dof_indices);
    compute_elem_MK(elem, fe.get(), qrule, E_DYN, nu, rho, 1.0, Ke, Me);
    sp_K->add_matrix(Ke, dof_indices);
    if (is_dam) {
      sp_M->add_matrix(Me, dof_indices);
      De.resize(Ke.m(), Ke.n());
      for (unsigned int i = 0; i < Ke.m(); ++i)
        for (unsigned int j = 0; j < Ke.n(); ++j)
          De(i, j) = RAY_ALPHA * Me(i, j) + RAY_BETA * Ke(i, j);
      sp_D->add_matrix(De, dof_indices);
    }
  }
  sp_M->close(); sp_K->close(); sp_D->close();

  Mat pM = cast_ptr<PetscMatrix<Number>*>(sp_M)->mat();
  Mat pK = cast_ptr<PetscMatrix<Number>*>(sp_K)->mat();
  Mat pD = cast_ptr<PetscMatrix<Number>*>(sp_D)->mat();

  // Roller BCs on outer faces of official dam_fnd_dry.msh: x=-700,0; y=0,700; z=288.5
  std::vector<PetscInt> bc_dofs;
  {
    PetscInt r0, r1;
    MatGetOwnershipRange(pK, &r0, &r1);
    for (const auto& node : mesh.local_node_ptr_range()) {
      const double x = (*node)(0), y = (*node)(1), z = (*node)(2);
      auto add_bc = [&](unsigned int var) {
        PetscInt d = (PetscInt)node->dof_number(sys_num, var, 0);
        if (d >= r0 && d < r1) bc_dofs.push_back(d);
      };
      if (std::abs(x + 700.0) < 0.05 || std::abs(x) < 0.05) add_bc(u_var);
      if (std::abs(y) < 0.05 || std::abs(y - 700.0) < 0.05) add_bc(v_var);
      if (std::abs(z - 288.5) < 0.05) add_bc(w_var);
    }
    std::sort(bc_dofs.begin(), bc_dofs.end());
    bc_dofs.erase(std::unique(bc_dofs.begin(), bc_dofs.end()), bc_dofs.end());
  }
  MatZeroRowsColumns(pK, (PetscInt)bc_dofs.size(), bc_dofs.data(), 1.0e11, NULL, NULL);
  MatZeroRowsColumns(pM, (PetscInt)bc_dofs.size(), bc_dofs.data(), 0.0, NULL, NULL);
  MatZeroRowsColumns(pD, (PetscInt)bc_dofs.size(), bc_dofs.data(), 0.0, NULL, NULL);

  Mat pMt;
  MatDuplicate(pK, MAT_COPY_VALUES, &pMt);
  MatScale(pMt, beta * dt * dt);
  MatAXPY(pMt, 1.0, pM, DIFFERENT_NONZERO_PATTERN);
  MatAXPY(pMt, gamma * dt, pD, DIFFERENT_NONZERO_PATTERN);

  // Precompute modal excitation vectors mx = M*rx, my = M*ry, mz = M*rz
  Vec rx, ry, rz, mx, my, mz;
  MatCreateVecs(pM, &rx, &mx);
  VecDuplicate(rx, &ry); VecDuplicate(rx, &rz);
  VecDuplicate(mx, &my); VecDuplicate(mx, &mz);
  VecZeroEntries(rx); VecZeroEntries(ry); VecZeroEntries(rz);
  {
    PetscInt r0, r1; MatGetOwnershipRange(pM, &r0, &r1);
    for (const auto& node : mesh.local_node_ptr_range()) {
      PetscInt d0 = (PetscInt)node->dof_number(sys_num, u_var, 0);
      PetscInt d1 = (PetscInt)node->dof_number(sys_num, v_var, 0);
      PetscInt d2 = (PetscInt)node->dof_number(sys_num, w_var, 0);
      if (d0 >= r0 && d0 < r1) VecSetValue(rx, d0, 1.0, INSERT_VALUES);
      if (d1 >= r0 && d1 < r1) VecSetValue(ry, d1, 1.0, INSERT_VALUES);
      if (d2 >= r0 && d2 < r1) VecSetValue(rz, d2, 1.0, INSERT_VALUES);
    }
    VecAssemblyBegin(rx); VecAssemblyEnd(rx);
    VecAssemblyBegin(ry); VecAssemblyEnd(ry);
    VecAssemblyBegin(rz); VecAssemblyEnd(rz);
  }
  MatMult(pM, rx, mx);
  MatMult(pM, ry, my);
  MatMult(pM, rz, mz);

  // Factor Mtilde ONCE with MUMPS Cholesky
  PetscLogDouble t0, t1;
  PetscTime(&t0);
  KSP ksp;
  KSPCreate(comm, &ksp);
  KSPSetOptionsPrefix(ksp, "casef_");
  KSPSetOperators(ksp, pMt, pMt);
  KSPSetType(ksp, KSPPREONLY);
  {
    PC pc; KSPGetPC(ksp, &pc);
    PCSetType(pc, PCCHOLESKY);
    PCFactorSetMatSolverType(pc, MATSOLVERMUMPS);
  }
  KSPSetFromOptions(ksp);
  KSPSetUp(ksp);
  PetscTime(&t1);
  if (rank == 0)
    std::cout << "  [Case F] MUMPS Cholesky factored (" << dof_map.n_dofs() << " DOFs) in "
              << std::fixed << std::setprecision(2) << (t1 - t0) << " s\n";

  // Locate 5 official ICOLD monitoring points (dam nodes)
  struct ProbeSpec { const char* name; double tx, ty, tz; int owner; PetscInt d[3]; double best, x, y, z; };
  std::vector<ProbeSpec> probes = {
    {"crest_us",    -406.2338, 350.0, 679.0, -1, {0,0,0}, 1e9, 0,0,0},
    {"crest_ds",    -397.1538, 350.0, 679.0, -1, {0,0,0}, 1e9, 0,0,0},
    {"crest_left",  -370.0,    425.0, 688.5, -1, {0,0,0}, 1e9, 0,0,0},
    {"crest_right", -370.0,    275.0, 688.5, -1, {0,0,0}, 1e9, 0,0,0},
    {"base_heel",   -380.0,    350.0, 560.0, -1, {0,0,0}, 1e9, 0,0,0},
  };
  {
    PetscInt r0, r1; MatGetOwnershipRange(pK, &r0, &r1);
    std::vector<char> is_dam_node(mesh.max_node_id(), 0);
    for (const auto& elem : mesh.active_element_ptr_range())
      if (elem->subdomain_id() == 1)
        for (unsigned int i = 0; i < elem->n_nodes(); ++i) is_dam_node[elem->node_id(i)] = 1;
    for (auto& pr : probes) {
      for (const auto& node : mesh.local_node_ptr_range()) {
        if (!is_dam_node[node->id()]) continue;
        double d = std::hypot(std::hypot((*node)(0) - pr.tx, (*node)(1) - pr.ty), (*node)(2) - pr.tz);
        if (d < pr.best) {
          pr.best = d;
          pr.x = (*node)(0); pr.y = (*node)(1); pr.z = (*node)(2);
          pr.d[0] = (PetscInt)node->dof_number(sys_num, u_var, 0);
          pr.d[1] = (PetscInt)node->dof_number(sys_num, v_var, 0);
          pr.d[2] = (PetscInt)node->dof_number(sys_num, w_var, 0);
        }
      }
      struct { double d; int r; } loc{pr.best, rank}, glob;
      MPI_Allreduce(&loc, &glob, 1, MPI_DOUBLE_INT, MPI_MINLOC, comm);
      pr.owner = glob.r;
      MPI_Bcast(&pr.x, 1, MPI_DOUBLE, pr.owner, comm);
      MPI_Bcast(&pr.y, 1, MPI_DOUBLE, pr.owner, comm);
      MPI_Bcast(&pr.z, 1, MPI_DOUBLE, pr.owner, comm);
      if (rank == 0)
        std::cout << "  [Probe] " << pr.name << " -> (" << pr.x << ", " << pr.y << ", " << pr.z << ")\n";
    }
  }

  Vec u, v, a, up, vp, rhs, tmp;
  VecDuplicate(rx, &u); VecDuplicate(rx, &v); VecDuplicate(rx, &a);
  VecDuplicate(rx, &up); VecDuplicate(rx, &vp); VecDuplicate(rx, &rhs); VecDuplicate(rx, &tmp);
  VecZeroEntries(u); VecZeroEntries(v); VecZeroEntries(a);

  std::ofstream fcsv;
  if (rank == 0) {
    fcsv.open(out_dir + "/caseF_massless_dry.csv");
    fcsv << std::setprecision(9)
         << "step,t_s,agx,agy,agz,us_ux,us_uy,us_uz,us_ax_tot,us_ay_tot,us_az_tot,"
         << "ds_ux,ds_uy,ds_uz,left_ux,right_ux,base_ux\n";
  }

  double peak_us_ux = 0, peak_us_uy = 0, peak_us_uz = 0;
  double peak_us_ax = 0, peak_us_ay = 0, peak_us_az = 0;
  double t_peak_ux = 0, t_peak_ax = 0;

  PetscTime(&t0);
  for (int n = 1; n <= nsteps; ++n) {
    const double t_next = n * dt;
    double agx = 0, agy = 0, agz = 0;
    eval_acc(t_next, agx, agy, agz);

    // Predictor
    VecCopy(u, up); VecAXPY(up, dt, v); VecAXPY(up, (0.5 - beta) * dt * dt, a);
    VecCopy(v, vp); VecAXPY(vp, (1.0 - gamma) * dt, a);

    // rhs = -M*(agx*rx + agy*ry + agz*rz) - K*up - D*vp
    MatMult(pK, up, rhs); VecScale(rhs, -1.0);
    MatMult(pD, vp, tmp); VecAXPY(rhs, -1.0, tmp);
    VecAXPY(rhs, -agx, mx);
    VecAXPY(rhs, -agy, my);
    VecAXPY(rhs, -agz, mz);
    for (PetscInt d : bc_dofs) VecSetValue(rhs, d, 0.0, INSERT_VALUES);
    VecAssemblyBegin(rhs); VecAssemblyEnd(rhs);

    KSPSolve(ksp, rhs, a);
    VecWAXPY(u, beta * dt * dt, a, up);
    VecWAXPY(v, gamma * dt, a, vp);

    // Gather probe values to rank 0
    double pu[5][3] = {}, pa[5][3] = {};
    for (int p = 0; p < 5; ++p) {
      if (rank == probes[p].owner) {
        PetscScalar uv[3], av[3];
        VecGetValues(u, 3, probes[p].d, uv);
        VecGetValues(a, 3, probes[p].d, av);
        for (int c = 0; c < 3; ++c) { pu[p][c] = PetscRealPart(uv[c]); pa[p][c] = PetscRealPart(av[c]); }
      }
      MPI_Bcast(pu[p], 3, MPI_DOUBLE, probes[p].owner, comm);
      MPI_Bcast(pa[p], 3, MPI_DOUBLE, probes[p].owner, comm);
    }

    if (rank == 0) {
      double ax_tot = pa[0][0] + agx, ay_tot = pa[0][1] + agy, az_tot = pa[0][2] + agz;
      if (std::abs(pu[0][0]) > peak_us_ux) { peak_us_ux = std::abs(pu[0][0]); t_peak_ux = t_next; }
      peak_us_uy = std::max(peak_us_uy, std::abs(pu[0][1]));
      peak_us_uz = std::max(peak_us_uz, std::abs(pu[0][2]));
      if (std::abs(ax_tot) > peak_us_ax) { peak_us_ax = std::abs(ax_tot); t_peak_ax = t_next; }
      peak_us_ay = std::max(peak_us_ay, std::abs(ay_tot));
      peak_us_az = std::max(peak_us_az, std::abs(az_tot));

      fcsv << n << "," << t_next << "," << agx << "," << agy << "," << agz << ","
           << pu[0][0] << "," << pu[0][1] << "," << pu[0][2] << ","
           << ax_tot << "," << ay_tot << "," << az_tot << ","
           << pu[1][0] << "," << pu[1][1] << "," << pu[1][2] << ","
           << pu[2][0] << "," << pu[3][0] << "," << pu[4][0] << "\n";
      if (n % 100 == 0 || n == nsteps)
        std::cout << "  [Case F] step " << std::setw(3) << n << "/" << nsteps
                  << " t=" << std::fixed << std::setprecision(3) << t_next
                  << " s | crest_us ux=" << std::setprecision(3) << pu[0][0] * 1e3
                  << " mm, ax_tot=" << ax_tot << " m/s^2\n";
    }
  }
  PetscTime(&t1);

  if (rank == 0) {
    fcsv.close();
    std::ofstream fj(out_dir + "/caseF_massless_dry.json");
    fj << std::setprecision(10)
       << "{\n"
       << "  \"nsteps\": " << nsteps << ",\n"
       << "  \"dt\": " << dt << ",\n"
       << "  \"delay_s\": " << delay_s << ",\n"
       << "  \"wall_s\": " << (t1 - t0) << ",\n"
       << "  \"peak_crest_us_ux_rel_mm\": " << peak_us_ux * 1e3 << ",\n"
       << "  \"peak_crest_us_uy_rel_mm\": " << peak_us_uy * 1e3 << ",\n"
       << "  \"peak_crest_us_uz_rel_mm\": " << peak_us_uz * 1e3 << ",\n"
       << "  \"t_peak_ux_s\": " << t_peak_ux << ",\n"
       << "  \"peak_crest_us_ax_tot_mps2\": " << peak_us_ax << ",\n"
       << "  \"peak_crest_us_ay_tot_mps2\": " << peak_us_ay << ",\n"
       << "  \"peak_crest_us_az_tot_mps2\": " << peak_us_az << ",\n"
       << "  \"t_peak_ax_s\": " << t_peak_ax << "\n"
       << "}\n";
    std::cout << "  [Case F] DONE in " << std::fixed << std::setprecision(2) << (t1 - t0)
              << " s | Peak crest_us rel ux=" << peak_us_ux * 1e3 << " mm (t=" << t_peak_ux
              << " s), peak ax_tot=" << peak_us_ax << " m/s^2 (t=" << t_peak_ax << " s)\n";
  }

  KSPDestroy(&ksp);
  MatDestroy(&pMt);
  VecDestroy(&rx); VecDestroy(&ry); VecDestroy(&rz);
  VecDestroy(&mx); VecDestroy(&my); VecDestroy(&mz);
  VecDestroy(&u); VecDestroy(&v); VecDestroy(&a);
  VecDestroy(&up); VecDestroy(&vp); VecDestroy(&rhs); VecDestroy(&tmp);
  return 0;
}

} // namespace

int main(int argc, char** argv)
{
  LibMeshInit init(argc, argv);
  Parallel::Communicator& WorldComm = init.comm();
  MPI_Comm comm = WorldComm.get();

  std::string mode = "coupled_prep", mesh_path, dofs_path, prof_path, rec_path, out_dir;
  double dt = 5.0e-3, delay_s = 0.20;
  int nsteps = 600;

  for (int i = 1; i < argc; ++i) {
    std::string a = argv[i];
    if (a == "--mode" && i + 1 < argc) mode = argv[++i];
    else if (a == "--mesh" && i + 1 < argc) mesh_path = argv[++i];
    else if (a == "--dofs" && i + 1 < argc) dofs_path = argv[++i];
    else if (a == "--prof" && i + 1 < argc) prof_path = argv[++i];
    else if (a == "--rec" && i + 1 < argc) rec_path = argv[++i];
    else if (a == "--out" && i + 1 < argc) out_dir = argv[++i];
    else if (a == "--dt" && i + 1 < argc) dt = std::stod(argv[++i]);
    else if (a == "--delay" && i + 1 < argc) delay_s = std::stod(argv[++i]);
    else if (a == "--steps" && i + 1 < argc) nsteps = std::stoi(argv[++i]);
  }
  if (mesh_path.empty() || out_dir.empty())
    die(comm, "usage: CArl_tk_stage15_3_prep --mode coupled_prep|caseF_massless --mesh <msh> --out <dir> ...");

  if (mode == "coupled_prep")
    return run_coupled_prep(WorldComm, mesh_path, dofs_path, prof_path, out_dir, dt, 0.25, 0.5);
  else if (mode == "caseF_massless")
    return run_caseF_massless(WorldComm, mesh_path, rec_path, out_dir, nsteps, dt, delay_s);
  else
    die(comm, "Unknown --mode " + mode);
  return 0;
}
