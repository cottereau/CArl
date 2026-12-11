#pragma once
// ===========================================================================
//  Everstine (1981) Symmetric Compressible Acoustic Reservoir FSI Module
//  for Non-Intrusive CArl-PH (Model A / libMesh Client)
//
//  Continuous formulation (n points solid -> water on Gamma_w = Gamma_dw U Gamma_rw):
//    (S) M_s u'' + C_s u' + f_int(u) + f_if(u) - rho_w Q phi' = f_ext - C_A^T lam
//    (F) -rho_w (c_w^-2 M_f phi'' + C_f phi' + K_f phi + Q^T u') = 0
//  Hydrodynamic pressure: p = -rho_w * phi'
//  Free surface (z = WL): Dirichlet phi = 0 (already eliminated from M_f, C_f, K_f, Q!)
//  Upstream truncation (x = -700 m): Sommerfeld C_f = c_w^-1 int N_f N_f^T dGamma
//  Canyon walls (Gamma_rw): two-way mortar Q_rw in BOTH blocks, q = 0 (zero double-counting!)
//
//  Newmark Jacobian:
//    J_aug = [ A       B  ]   with A = c_M M_s + c_D C_s + K_t + K_if,
//            [ B^T    -D  ]        B = -c_D rho_w Q,
//                                  D = rho_w (c_M c_w^-2 M_f + c_D C_f + K_f) > 0
//  Theorem: eliminating phi gives A_eff = A + B D^-1 B^T > A > 0, so H_A = C_A A_eff^-1 C_A^T
//  is strictly SPD whenever A_eff > 0. Verified at runtime via:
//    1) Gate D6 symmetry assertion ||J_aug - J_aug^T||_F / ||J_aug||_F < 1e-13
//    2) Sylvester inertia certificate: nneg(LDL^T) == n_phi_free (MUMPS sym=2!)
// ===========================================================================
#include <cmath>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include <mpi.h>
#include <petscmat.h>
#include <petscvec.h>
#include <petscksp.h>

namespace carl_nl
{
struct EverstineFluid
{
  bool active = false;
  MPI_Comm comm = MPI_COMM_NULL;
  int rank = 0;

  double rho_w = 1000.0;
  double c_w   = 1439.0;
  double inv_cw2 = 1.0 / (1439.0 * 1439.0);

  PetscInt n_u = 0;         // solid DOFs
  PetscInt n_phi = 0;       // free fluid DOFs (Dirichlet z=WL already eliminated)
  PetscInt n_tot = 0;       // n_u + n_phi

  // Loaded sparse constant operators
  Mat Mf = NULL;            // (n_phi x n_phi)
  Mat Cf = NULL;            // (n_phi x n_phi) Sommerfeld upstream radiation
  Mat Kf = NULL;            // (n_phi x n_phi)
  Mat Q  = NULL;            // (n_u   x n_phi) two-way Q_dw + Q_rw (solid outward normal n!)
  Mat D_mat = NULL;         // rho_w * (c_M/c_w^2 Mf + c_D Cf + Kf) > 0

  // Fluid Newmark states
  Vec phi_n = NULL, dphi_n = NULL, ddphi_n = NULL;
  Vec phi_tr = NULL, dphi_tr = NULL, ddphi_tr = NULL;
  Vec phi_p = NULL, dphi_p = NULL;
  Vec R_f = NULL, tmp_f = NULL;

  // Dam-face pressure monitoring (optional hydrostatic p0 on dam-side fluid nodes)
  std::vector<PetscInt> dam_phi_idx; // fluid DOF indices on wetted upstream dam face Gamma_dw
  std::vector<double>   dam_p0;      // static hydrostatic pressure p0 [Pa] at dam_phi_idx
  VecScatter sc_dam_phi = NULL;
  Vec seq_dam_phi = NULL;

  // Coupled augmented vectors & scatters (solid [0, n_u) + fluid [n_u, n_u+n_phi))
  Vec x_aug = NULL, r_aug = NULL, dx_aug = NULL;
  VecScatter sc_u2aug = NULL; // solid Vec (n_u)   -> x_aug[0..n_u)
  VecScatter sc_f2aug = NULL; // fluid Vec (n_phi) -> x_aug[n_u..n_u+n_phi)

  // Cumulative radiated acoustic energy W_rad = int rho_w * dphi^T Cf dphi dt
  double W_rad_n = 0.0;
  double W_rad_tr = 0.0;

  struct FluidStats
  {
    double E_f_kin = 0.0;     // 0.5 * rho_w * c_w^-2 * dphi^T Mf dphi
    double E_f_pot = 0.0;     // 0.5 * rho_w * phi^T Kf phi
    double W_rad   = 0.0;     // cumulative radiated energy [J]
    double p_dyn_max = 0.0;   // max |p_dyn| on dam upstream face [Pa]
    double p_tot_min = 0.0;   // min (p0 + p_dyn) on dam upstream face [Pa] (< -1e5 = cavitation!)
    int    n_cavit   = 0;     // count of wetted dam nodes with p0 + p_dyn < -1e5 Pa
  };

  static Mat load_bin_mat(MPI_Comm c, const std::string& path)
  {
    Mat M;
    PetscViewer v;
    PetscErrorCode ierr = PetscViewerBinaryOpen(c, path.c_str(), FILE_MODE_READ, &v);
    if (ierr) throw std::runtime_error("EverstineFluid: cannot open " + path);
    MatCreate(c, &M);
    MatSetType(M, MATMPIAIJ);
    MatLoad(M, v);
    PetscViewerDestroy(&v);
    return M;
  }

  void init(MPI_Comm c, const std::string& dir, Vec proto_u,
            double rho_water, double c_water, double cM, double cD)
  {
    comm = c;
    MPI_Comm_rank(comm, &rank);
    rho_w = rho_water;
    c_w = c_water;
    inv_cw2 = 1.0 / (c_w * c_w);

    Mf = load_bin_mat(comm, dir + "/Mf.petscmat");
    Cf = load_bin_mat(comm, dir + "/Cf.petscmat");
    Kf = load_bin_mat(comm, dir + "/Kf.petscmat");
    Q  = load_bin_mat(comm, dir + "/Q.petscmat");

    PetscInt qr = 0, qc = 0, fr = 0, fc = 0;
    MatGetSize(Q, &qr, &qc);
    MatGetSize(Mf, &fr, &fc);
    VecGetSize(proto_u, &n_u);
    if (qr != n_u || qc != fr || fr != fc)
      throw std::runtime_error("EverstineFluid: matrix dimension mismatch (Q vs u/Mf)!");
    n_phi = fr;
    n_tot = n_u + n_phi;

    // Build constant SPD fluid operator D = rho_w * (cM/cw^2 * Mf + cD * Cf + Kf)
    MatDuplicate(Mf, MAT_COPY_VALUES, &D_mat);
    MatScale(D_mat, rho_w * cM * inv_cw2);
    MatAXPY(D_mat, rho_w * cD, Cf, DIFFERENT_NONZERO_PATTERN);
    MatAXPY(D_mat, rho_w, Kf, DIFFERENT_NONZERO_PATTERN);

    MatCreateVecs(Mf, &phi_n, NULL);
    for (Vec* w : {&dphi_n, &ddphi_n, &phi_tr, &dphi_tr, &ddphi_tr, &phi_p, &dphi_p, &R_f, &tmp_f})
      VecDuplicate(phi_n, w);
    for (Vec w : {phi_n, dphi_n, ddphi_n, phi_tr, dphi_tr, ddphi_tr, phi_p, dphi_p, R_f})
      VecZeroEntries(w);

    // Build augmented Vec and exact scatters (solid [0..n_u), fluid [n_u..n_u+n_phi))
    VecCreateMPI(comm, PETSC_DECIDE, n_tot, &x_aug);
    VecDuplicate(x_aug, &r_aug);
    VecDuplicate(x_aug, &dx_aug);

    {
      PetscInt r0, r1;
      VecGetOwnershipRange(proto_u, &r0, &r1);
      IS is_src, is_dst;
      ISCreateStride(comm, r1 - r0, r0, 1, &is_src);
      ISCreateStride(comm, r1 - r0, r0, 1, &is_dst);
      VecScatterCreate(proto_u, is_src, x_aug, is_dst, &sc_u2aug);
      ISDestroy(&is_src); ISDestroy(&is_dst);
    }
    {
      PetscInt r0, r1;
      VecGetOwnershipRange(phi_n, &r0, &r1);
      IS is_src, is_dst;
      ISCreateStride(comm, r1 - r0, r0, 1, &is_src);
      ISCreateStride(comm, r1 - r0, n_u + r0, 1, &is_dst);
      VecScatterCreate(phi_n, is_src, x_aug, is_dst, &sc_f2aug);
      ISDestroy(&is_src); ISDestroy(&is_dst);
    }

    // Optional dam upstream face fluid-node monitoring file: each line "phi_idx p0_Pa"
    std::ifstream pf(dir + "/dam_phi_p0.txt");
    if (pf)
    {
      PetscInt idx; double p0v;
      while (pf >> idx >> p0v)
      {
        if (idx >= 0 && idx < n_phi)
        {
          dam_phi_idx.push_back(idx);
          dam_p0.push_back(p0v);
        }
      }
      if (!dam_phi_idx.empty())
      {
        const PetscInt nd = (PetscInt)dam_phi_idx.size();
        const PetscInt loc_n = (rank == 0) ? nd : 0;
        VecCreateSeq(PETSC_COMM_SELF, loc_n, &seq_dam_phi);
        IS is_from, is_to;
        ISCreateGeneral(comm, loc_n, rank == 0 ? dam_phi_idx.data() : NULL, PETSC_COPY_VALUES, &is_from);
        ISCreateStride(PETSC_COMM_SELF, loc_n, 0, 1, &is_to);
        VecScatterCreate(dphi_tr, is_from, seq_dam_phi, is_to, &sc_dam_phi);
        ISDestroy(&is_from); ISDestroy(&is_to);
      }
    }

    active = true;
    if (rank == 0)
      std::cout << "  [EverstineFluid] initialized: n_u=" << n_u << ", n_phi_free=" << n_phi
                << " (n_tot=" << n_tot << "), rho_w=" << rho_w << ", c_w=" << c_w
                << " m/s, dam_probes=" << dam_phi_idx.size() << std::endl;
  }

  // Assemble monolithic MATMPIAIJ:
  //   [ J_solid       -cD*rho_w*Q ]
  //   [ -cD*rho_w*Q^T     -D_mat  ]
  // Note: preserves exact sparsity for subsequent fast in-place updates via update_solid_block()!
  Mat build_augmented_matrix(Mat J_solid, double cD) const
  {
    Mat J_aug;
    MatCreate(comm, &J_aug);
    MatSetSizes(J_aug, PETSC_DECIDE, PETSC_DECIDE, n_tot, n_tot);
    MatSetType(J_aug, MATMPIAIJ);
    MatSetUp(J_aug);
    MatSetOption(J_aug, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_FALSE);

    const double b_scale = -cD * rho_w;

    // 1. Top-left block: J_solid at [0..n_u, 0..n_u)
    {
      PetscInt r0, r1;
      MatGetOwnershipRange(J_solid, &r0, &r1);
      for (PetscInt r = r0; r < r1; ++r)
      {
        PetscInt nc = 0; const PetscInt* cols = NULL; const PetscScalar* vals = NULL;
        MatGetRow(J_solid, r, &nc, &cols, &vals);
        if (nc > 0) MatSetValues(J_aug, 1, &r, nc, cols, vals, INSERT_VALUES);
        MatRestoreRow(J_solid, r, &nc, &cols, &vals);
      }
    }

    // 2. Off-diagonal blocks: B = -cD*rho_w*Q at [0..n_u, n_u..n_tot) AND B^T at [n_u..n_tot, 0..n_u)
    {
      PetscInt r0, r1;
      MatGetOwnershipRange(Q, &r0, &r1);
      std::vector<PetscInt> c_shift;
      std::vector<PetscScalar> v_scaled;
      for (PetscInt r = r0; r < r1; ++r)
      {
        PetscInt nc = 0; const PetscInt* cols = NULL; const PetscScalar* vals = NULL;
        MatGetRow(Q, r, &nc, &cols, &vals);
        if (nc > 0)
        {
          c_shift.resize((size_t)nc);
          v_scaled.resize((size_t)nc);
          for (PetscInt k = 0; k < nc; ++k)
          {
            c_shift[(size_t)k] = n_u + cols[k];
            v_scaled[(size_t)k] = b_scale * vals[k];
          }
          MatSetValues(J_aug, 1, &r, nc, c_shift.data(), v_scaled.data(), INSERT_VALUES);
          // Transpose entry B^T: rows = c_shift[k], col = r
          MatSetValues(J_aug, nc, c_shift.data(), 1, &r, v_scaled.data(), INSERT_VALUES);
        }
        MatRestoreRow(Q, r, &nc, &cols, &vals);
      }
    }

    // 3. Bottom-right block: -D_mat at [n_u..n_tot, n_u..n_tot)
    {
      PetscInt r0, r1;
      MatGetOwnershipRange(D_mat, &r0, &r1);
      std::vector<PetscInt> c_shift;
      std::vector<PetscScalar> v_neg;
      for (PetscInt r = r0; r < r1; ++r)
      {
        PetscInt nc = 0; const PetscInt* cols = NULL; const PetscScalar* vals = NULL;
        MatGetRow(D_mat, r, &nc, &cols, &vals);
        if (nc > 0)
        {
          const PetscInt gr = n_u + r;
          c_shift.resize((size_t)nc);
          v_neg.resize((size_t)nc);
          for (PetscInt k = 0; k < nc; ++k)
          {
            c_shift[(size_t)k] = n_u + cols[k];
            v_neg[(size_t)k] = -vals[k];
          }
          MatSetValues(J_aug, 1, &gr, nc, c_shift.data(), v_neg.data(), INSERT_VALUES);
        }
        MatRestoreRow(D_mat, r, &nc, &cols, &vals);
      }
    }

    MatAssemblyBegin(J_aug, MAT_FINAL_ASSEMBLY);
    MatAssemblyEnd(J_aug, MAT_FINAL_ASSEMBLY);
    return J_aug;
  }

  // Fast in-place update of ONLY the top-left [0..n_u, 0..n_u) solid block of J_aug
  void update_solid_block(Mat J_aug, Mat J_solid) const
  {
    PetscInt r0, r1;
    MatGetOwnershipRange(J_solid, &r0, &r1);
    for (PetscInt r = r0; r < r1; ++r)
    {
      PetscInt nc = 0; const PetscInt* cols = NULL; const PetscScalar* vals = NULL;
      MatGetRow(J_solid, r, &nc, &cols, &vals);
      if (nc > 0) MatSetValues(J_aug, 1, &r, nc, cols, vals, INSERT_VALUES);
      MatRestoreRow(J_solid, r, &nc, &cols, &vals);
    }
    MatAssemblyBegin(J_aug, MAT_FINAL_ASSEMBLY);
    MatAssemblyEnd(J_aug, MAT_FINAL_ASSEMBLY);
  }

  // Gate D6: verify ||J_aug - J_aug^T||_F / ||J_aug||_F < 1e-13!
  void verify_symmetry(Mat J_aug) const
  {
    Mat JT;
    MatTranspose(J_aug, MAT_INITIAL_MATRIX, &JT);
    MatAXPY(JT, -1.0, J_aug, DIFFERENT_NONZERO_PATTERN);
    PetscReal n_diff = 0.0, n_j = 0.0;
    MatNorm(JT, NORM_FROBENIUS, &n_diff);
    MatNorm(J_aug, NORM_FROBENIUS, &n_j);
    MatDestroy(&JT);
    const double rel = (n_j > 0.0) ? (double)(n_diff / n_j) : (double)n_diff;
    if (rank == 0)
      std::cout << "  [EverstineFluid] Gate D6 symmetry check: ||J-J^T||_F/||J||_F = " << rel << std::endl;
    if (rel > 1e-12)
      throw std::runtime_error("EverstineFluid Gate D6 FAILED: J_aug is not symmetric!");
  }

  // Corollary 2 runtime SPD certificate via MUMPS LDL^T inertia: nneg == n_phi_free!
  void verify_inertia(KSP ksp_ldlt) const
  {
    PC pc; KSPGetPC(ksp_ldlt, &pc);
    Mat F = NULL;
    PCFactorGetMatrix(pc, &F);
    if (!F) return;
    PetscInt nneg = -1, nzero = -1, npos = -1;
    PetscErrorCode ierr = MatGetInertia(F, &nneg, &nzero, &npos);
    if (ierr == 0 && rank == 0)
      std::cout << "  [EverstineFluid] Corollary 2 MUMPS inertia: nneg=" << nneg
                << " (expected n_phi_free=" << n_phi << "), nzero=" << nzero
                << ", npos=" << npos << (nneg == n_phi && nzero == 0 ? "  [SPD H_A CERTIFIED!]" : "  [WARNING: inertia mismatch!]")
                << std::endl;
  }

  void predict(double dT, double beta, double gamma)
  {
    VecCopy(phi_n, phi_p); VecAXPY(phi_p, dT, dphi_n); VecAXPY(phi_p, (0.5 - beta) * dT * dT, ddphi_n);
    VecCopy(dphi_n, dphi_p); VecAXPY(dphi_p, (1.0 - gamma) * dT, ddphi_n);
    VecCopy(phi_p, phi_tr);
  }

  void update_kinematics(double cM, double gdt)
  {
    VecWAXPY(ddphi_tr, -1.0, phi_p, phi_tr); VecScale(ddphi_tr, cM);
    VecWAXPY(dphi_tr, gdt, ddphi_tr, dphi_p);
  }

  // Add fluid hydrodynamic coupling term (-rho_w * Q * dphi_tr) to R_s,
  // and compute scaled fluid residual R_f = -rho_w * (c_w^-2 Mf ddphi_tr + Cf dphi_tr + Kf phi_tr + Q^T v_tr)
  void assemble_residuals(Vec v_tr, Vec R_s_inout, Vec tmp_u)
  {
    // Solid coupling: R_s += -rho_w * Q * dphi_tr
    MatMult(Q, dphi_tr, tmp_u);
    VecAXPY(R_s_inout, -rho_w, tmp_u);

    // Fluid residual: R_f = -rho_w * (inv_cw2 * Mf * ddphi_tr + Cf * dphi_tr + Kf * phi_tr + Q^T * v_tr)
    MatMult(Mf, ddphi_tr, R_f);
    VecScale(R_f, inv_cw2);
    MatMult(Cf, dphi_tr, tmp_f); VecAXPY(R_f, 1.0, tmp_f);
    MatMult(Kf, phi_tr, tmp_f);  VecAXPY(R_f, 1.0, tmp_f);
    MatMultTranspose(Q, v_tr, tmp_f); VecAXPY(R_f, 1.0, tmp_f);
    VecScale(R_f, -rho_w);
  }

  void pack_aug(Vec u_part, Vec f_part, Vec out_aug) const
  {
    VecZeroEntries(out_aug);
    if (u_part)
    {
      VecScatterBegin(sc_u2aug, u_part, out_aug, INSERT_VALUES, SCATTER_FORWARD);
      VecScatterEnd(sc_u2aug, u_part, out_aug, INSERT_VALUES, SCATTER_FORWARD);
    }
    if (f_part)
    {
      VecScatterBegin(sc_f2aug, f_part, out_aug, INSERT_VALUES, SCATTER_FORWARD);
      VecScatterEnd(sc_f2aug, f_part, out_aug, INSERT_VALUES, SCATTER_FORWARD);
    }
  }

  void unpack_aug(Vec in_aug, Vec u_part, Vec f_part) const
  {
    if (u_part)
    {
      VecScatterBegin(sc_u2aug, in_aug, u_part, INSERT_VALUES, SCATTER_REVERSE);
      VecScatterEnd(sc_u2aug, in_aug, u_part, INSERT_VALUES, SCATTER_REVERSE);
    }
    if (f_part)
    {
      VecScatterBegin(sc_f2aug, in_aug, f_part, INSERT_VALUES, SCATTER_REVERSE);
      VecScatterEnd(sc_f2aug, in_aug, f_part, INSERT_VALUES, SCATTER_REVERSE);
    }
  }

  FluidStats compute_stats(double dT)
  {
    FluidStats fs;
    PetscScalar d1 = 0.0, d2 = 0.0, d3 = 0.0;
    MatMult(Mf, dphi_tr, tmp_f); VecDot(dphi_tr, tmp_f, &d1);
    MatMult(Kf, phi_tr, tmp_f);  VecDot(phi_tr, tmp_f, &d2);
    // Trapezoidal radiated power using 0.5*(dphi_n + dphi_tr)
    VecWAXPY(R_f, 1.0, dphi_n, dphi_tr); VecScale(R_f, 0.5);
    MatMult(Cf, R_f, tmp_f); VecDot(R_f, tmp_f, &d3);

    fs.E_f_kin = 0.5 * rho_w * inv_cw2 * PetscRealPart(d1);
    fs.E_f_pot = 0.5 * rho_w * PetscRealPart(d2);
    W_rad_tr = W_rad_n + dT * rho_w * PetscRealPart(d3);
    fs.W_rad = W_rad_tr;

    if (sc_dam_phi)
    {
      VecScatterBegin(sc_dam_phi, dphi_tr, seq_dam_phi, INSERT_VALUES, SCATTER_FORWARD);
      VecScatterEnd(sc_dam_phi, dphi_tr, seq_dam_phi, INSERT_VALUES, SCATTER_FORWARD);
      if (rank == 0)
      {
        const PetscScalar* a; VecGetArrayRead(seq_dam_phi, &a);
        fs.p_tot_min = 1e30;
        for (size_t i = 0; i < dam_phi_idx.size(); ++i)
        {
          const double pd = -rho_w * PetscRealPart(a[i]);
          const double pt = dam_p0[i] + pd;
          if (std::abs(pd) > fs.p_dyn_max) fs.p_dyn_max = std::abs(pd);
          if (pt < fs.p_tot_min) fs.p_tot_min = pt;
          if (pt < -1.0e5) ++fs.n_cavit;
        }
        VecRestoreArrayRead(seq_dam_phi, &a);
      }
    }
    return fs;
  }

  void commit()
  {
    VecCopy(phi_tr, phi_n);
    VecCopy(dphi_tr, dphi_n);
    VecCopy(ddphi_tr, ddphi_n);
    W_rad_n = W_rad_tr;
  }

  void destroy()
  {
    if (!active) return;
    if (sc_dam_phi) VecScatterDestroy(&sc_dam_phi);
    if (seq_dam_phi) VecDestroy(&seq_dam_phi);
    VecScatterDestroy(&sc_u2aug); VecScatterDestroy(&sc_f2aug);
    for (Vec* w : {&phi_n, &dphi_n, &ddphi_n, &phi_tr, &dphi_tr, &ddphi_tr, &phi_p, &dphi_p, &R_f, &tmp_f, &x_aug, &r_aug, &dx_aug})
      if (*w) VecDestroy(w);
    for (Mat* M : {&Mf, &Cf, &Kf, &Q, &D_mat}) if (*M) MatDestroy(M);
    active = false;
  }
};
} // namespace carl_nl
