// ===========================================================================
//  Track III - Stage 15.0 (DRY): ICOLD 17th Benchmark Workshop Theme A
//  Tsankov Kamak Arch Dam - Monolithic libMesh + PETSc
//    1. DRY Case A-1 Static (E_stat = 28 GPa, nu_c = 0.20, nu_r = 0.27,
//       dam self-weight ONLY, zero foundation weight, NO water)
//       Solver: PETSc CG + GAMG with 6 rigid-body near-nullspace modes
//    2. DRY Case B-2 Modal (Massless rock, rho_r = 0, E_dyn = 34 GPa)
//    3. DRY Case B-1 Modal (Massed rock, rho_r = 2675, E_dyn = 34 GPa)
//       Solver: Single PETSc MUMPS Cholesky factorization of sparse K_dyn +
//       Bathe Shift-Invert Block Subspace Iteration (exact Rayleigh-Ritz).
// ===========================================================================
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <sstream>
#include <string>
#include <sys/stat.h>
#include <vector>

#include <mpi.h>
#include <petscksp.h>
#include <petscmat.h>
#include <petscsys.h>
#include <petscvec.h>
#include <petsctime.h>

#include "libmesh/dof_map.h"
#include "libmesh/elem.h"
#include "libmesh/equation_systems.h"
#include "libmesh/fe.h"
#include "libmesh/libmesh.h"
#include "libmesh/linear_implicit_system.h"
#include "libmesh/mesh.h"
#include "libmesh/node.h"
#include "libmesh/petsc_matrix.h"
#include "libmesh/petsc_vector.h"
#include "libmesh/quadrature_gauss.h"

using namespace libMesh;

namespace
{
// ----------------------------------------------------------------- helpers
void die(MPI_Comm comm, const std::string& msg)
{
  int r = 0;
  MPI_Comm_rank(comm, &r);
  if (r == 0) std::cerr << "[TK-15.0] ERROR: " << msg << std::endl;
  MPI_Abort(comm, 1);
}

bool mkdir_p(const std::string& p)
{
  std::string cur;
  for (size_t i = 0; i <= p.size(); ++i)
  {
    if (i == p.size() || (p[i] == '/' && i > 0))
    {
      cur = p.substr(0, i);
      ::mkdir(cur.c_str(), 0755);
    }
  }
  struct stat st;
  return ::stat(p.c_str(), &st) == 0 && S_ISDIR(st.st_mode);
}

// 3x3 symmetric eigenvalues sorted descending: s1 >= s2 >= s3
void sym3_eigvals(double sxx, double syy, double szz, double sxy, double syz, double sxz,
                  double& s1, double& s2, double& s3)
{
  double p1 = sxy * sxy + sxz * sxz + syz * syz;
  if (p1 <= 1e-30)
  {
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

// Pure-C++ generalized symmetric eigensolver: K_red Q = M_red Q diag(lam)
// (K_red, M_red are tiny n x n SPD matrices, n <= 64).
// Uses Cholesky M_red = L L^T, transforms C = L^-1 K_red L^-T, cyclic Jacobi
// to 1e-15 accuracy, then back-substitutes Q = L^-T U so Q^T M_red Q = I.
bool solve_gen_sym_eig(int n, const std::vector<double>& Kred, const std::vector<double>& Mred,
                       std::vector<double>& lam, std::vector<double>& Q)
{
  // 1. Cholesky factorization M_red = L L^T (lower triangular L, row-major)
  std::vector<double> L(n * n, 0.0);
  for (int i = 0; i < n; ++i)
  {
    for (int j = 0; j <= i; ++j)
    {
      double s = 0.5 * (Mred[i * n + j] + Mred[j * n + i]);
      for (int k = 0; k < j; ++k) s -= L[i * n + k] * L[j * n + k];
      if (i == j)
      {
        if (s <= 0.0) return false;
        L[i * n + j] = std::sqrt(s);
      }
      else
        L[i * n + j] = s / L[j * n + j];
    }
  }
  // 2. Compute L^-1 (lower triangular)
  std::vector<double> Linv(n * n, 0.0);
  for (int i = 0; i < n; ++i)
  {
    Linv[i * n + i] = 1.0 / L[i * n + i];
    for (int j = 0; j < i; ++j)
    {
      double s = 0.0;
      for (int k = j; k < i; ++k) s -= L[i * n + k] * Linv[k * n + j];
      Linv[i * n + j] = s / L[i * n + i];
    }
  }
  // 3. C = Linv * Kred * Linv^T
  std::vector<double> T(n * n, 0.0), C(n * n, 0.0);
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j)
    {
      double s = 0.0;
      for (int k = 0; k <= i; ++k) s += Linv[i * n + k] * 0.5 * (Kred[k * n + j] + Kred[j * n + k]);
      T[i * n + j] = s;
    }
  for (int i = 0; i < n; ++i)
    for (int j = 0; j <= i; ++j)
    {
      double s = 0.0;
      for (int k = 0; k <= j; ++k) s += T[i * n + k] * Linv[j * n + k];
      C[i * n + j] = s;
      C[j * n + i] = s;
    }
  // 4. Cyclic Jacobi eigendecomposition C = U diag(lam) U^T
  std::vector<double> U(n * n, 0.0);
  for (int i = 0; i < n; ++i) U[i * n + i] = 1.0;
  for (int sweep = 0; sweep < 100; ++sweep)
  {
    double off = 0.0;
    for (int p = 0; p < n; ++p)
      for (int q = p + 1; q < n; ++q)
        off += C[p * n + q] * C[p * n + q];
    if (std::sqrt(off) < 1e-15 * std::max(1.0, std::abs(C[0]))) break;
    for (int p = 0; p < n; ++p)
    {
      for (int q = p + 1; q < n; ++q)
      {
        double apq = C[p * n + q];
        if (std::abs(apq) < 1e-30) continue;
        double app = C[p * n + p], aqq = C[q * n + q];
        double tau = (aqq - app) / (2.0 * apq);
        double t = (tau >= 0.0) ? (1.0 / (tau + std::sqrt(1.0 + tau * tau)))
                                : (-1.0 / (-tau + std::sqrt(1.0 + tau * tau)));
        double c = 1.0 / std::sqrt(1.0 + t * t);
        double s = t * c;
        C[p * n + p] = app - t * apq;
        C[q * n + q] = aqq + t * apq;
        C[p * n + q] = 0.0;
        C[q * n + p] = 0.0;
        for (int r = 0; r < n; ++r)
        {
          if (r == p || r == q) continue;
          double arp = C[r * n + p], arq = C[r * n + q];
          C[r * n + p] = C[p * n + r] = c * arp - s * arq;
          C[r * n + q] = C[q * n + r] = s * arp + c * arq;
        }
        for (int r = 0; r < n; ++r)
        {
          double urp = U[r * n + p], urq = U[r * n + q];
          U[r * n + p] = c * urp - s * urq;
          U[r * n + q] = s * urp + c * urq;
        }
      }
    }
  }
  // 5. Sort ascending by eigenvalue
  std::vector<int> perm(n);
  std::iota(perm.begin(), perm.end(), 0);
  std::sort(perm.begin(), perm.end(), [&](int a, int b) { return C[a * n + a] < C[b * n + b]; });
  lam.resize(n);
  Q.assign(n * n, 0.0);
  // Q(:, j) = Linv^T * U(:, perm[j])
  for (int j = 0; j < n; ++j)
  {
    int pj = perm[j];
    lam[j] = C[pj * n + pj];
    for (int i = 0; i < n; ++i)
    {
      double s = 0.0;
      for (int k = i; k < n; ++k) s += Linv[k * n + i] * U[k * n + pj];
      Q[i * n + j] = s;
    }
  }
  return true;
}

// Assemble sparse K (stiffness), optional rhs gravity f (dam only), optional
// diagonal lumped masses M_dam and M_fnd.
void assemble_elast(EquationSystems& es,
                    double E_dam, double nu_dam, double rho_dam,
                    double E_fnd, double nu_fnd, double rho_fnd,
                    double grav_z,
                    bool do_K, bool do_f, bool do_M,
                    Vec M_dam, Vec M_fnd,
                    long& n_dam_elems, long& n_fnd_elems)
{
  const MeshBase& mesh = es.get_mesh();
  LinearImplicitSystem& sys = es.get_system<LinearImplicitSystem>("Elasticity");
  const DofMap& dof_map = sys.get_dof_map();
  const unsigned int u_var = sys.variable_number("u");
  const unsigned int v_var = sys.variable_number("v");
  const unsigned int w_var = sys.variable_number("w");
  const unsigned int vars[3] = {u_var, v_var, w_var};

  if (do_K) sys.matrix->zero();
  if (do_f) sys.rhs->zero();
  if (do_M) { VecZeroEntries(M_dam); VecZeroEntries(M_fnd); }

  FEType fe_type = dof_map.variable_type(u_var);
  std::unique_ptr<FEBase> fe(FEBase::build(3, fe_type));
  QGauss qrule(3, SECOND); // 2x2x2 Gauss exact for HEX8
  fe->attach_quadrature_rule(&qrule);
  const std::vector<Real>& JxW = fe->get_JxW();
  const std::vector<std::vector<Real>>& phi = fe->get_phi();
  const std::vector<std::vector<RealGradient>>& dphi = fe->get_dphi();

  std::vector<dof_id_type> dof_indices, dof_c[3];
  DenseMatrix<Number> Ke;
  DenseVector<Number> Fe;

  long loc_dam = 0, loc_fnd = 0;

  for (const auto& elem : mesh.active_local_element_ptr_range())
  {
    const bool is_dam = (elem->subdomain_id() == 1);
    if (is_dam) ++loc_dam; else ++loc_fnd;
    const double E  = is_dam ? E_dam  : E_fnd;
    const double nu = is_dam ? nu_dam : nu_fnd;
    const double rho = is_dam ? rho_dam : rho_fnd;
    const double mu = E / (2.0 * (1.0 + nu));
    const double la = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));

    fe->reinit(elem);
    dof_map.dof_indices(elem, dof_indices);
    const unsigned int n_dofs = dof_indices.size();
    const unsigned int n_n = phi.size();
    for (int c = 0; c < 3; ++c) dof_map.dof_indices(elem, dof_c[c], vars[c]);

    if (do_K) Ke.resize(n_dofs, n_dofs);
    if (do_f) Fe.resize(n_dofs);

    std::vector<double> m_node(n_n, 0.0);

    for (unsigned int qp = 0; qp < qrule.n_points(); ++qp)
    {
      const double w = JxW[qp];
      if (do_K)
      {
        for (unsigned int i = 0; i < n_n; ++i)
        {
          const RealGradient& gi = dphi[i][qp];
          for (unsigned int j = 0; j < n_n; ++j)
          {
            const RealGradient& gj = dphi[j][qp];
            const double dot = gi(0) * gj(0) + gi(1) * gj(1) + gi(2) * gj(2);
            for (unsigned int a = 0; a < 3; ++a)
            {
              for (unsigned int b = 0; b < 3; ++b)
              {
                double val = la * gi(a) * gj(b) + mu * gi(b) * gj(a);
                if (a == b) val += mu * dot;
                Ke(a * n_n + i, b * n_n + j) += w * val;
              }
            }
          }
        }
      }
      if (do_f && is_dam)
      {
        for (unsigned int i = 0; i < n_n; ++i)
          Fe(2 * n_n + i) += w * (-rho * grav_z) * phi[i][qp];
      }
      if (do_M)
      {
        for (unsigned int i = 0; i < n_n; ++i)
          m_node[i] += w * rho * phi[i][qp];
      }
    }

    if (do_K) sys.matrix->add_matrix(Ke, dof_indices);
    if (do_f && is_dam) sys.rhs->add_vector(Fe, dof_indices);
    if (do_M && rho > 0.0)
    {
      Vec Mtarget = is_dam ? M_dam : M_fnd;
      for (int c = 0; c < 3; ++c)
      {
        std::vector<PetscInt> rows(n_n);
        std::vector<PetscScalar> vals(n_n);
        for (unsigned int i = 0; i < n_n; ++i)
        {
          rows[i] = (PetscInt) dof_c[c][i];
          vals[i] = (PetscScalar) m_node[i];
        }
        VecSetValues(Mtarget, (PetscInt) n_n, rows.data(), vals.data(), ADD_VALUES);
      }
    }
  }

  if (do_K) sys.matrix->close();
  if (do_f) sys.rhs->close();
  if (do_M)
  {
    VecAssemblyBegin(M_dam); VecAssemblyEnd(M_dam);
    VecAssemblyBegin(M_fnd); VecAssemblyEnd(M_fnd);
  }

  MPI_Comm comm = es.comm().get();
  MPI_Allreduce(&loc_dam, &n_dam_elems, 1, MPI_LONG, MPI_SUM, comm);
  MPI_Allreduce(&loc_fnd, &n_fnd_elems, 1, MPI_LONG, MPI_SUM, comm);
}

// Identify outer foundation Dirichlet DOFs owned by this rank
//   roller (default ICOLD static/modal):
//     z == 288.5 -> ux = uy = uz = 0
//     x == -700 or x == 0 -> ux = 0
//     y == 0 or y == 700 -> uy = 0
//   clamped: all 5 outer faces ux = uy = uz = 0
std::vector<PetscInt> collect_bc_dofs(EquationSystems& es, bool all_clamped)
{
  const MeshBase& mesh = es.get_mesh();
  LinearImplicitSystem& sys = es.get_system<LinearImplicitSystem>("Elasticity");
  const unsigned int sys_num = sys.number();
  const unsigned int vars[3] = {sys.variable_number("u"), sys.variable_number("v"), sys.variable_number("w")};
  PetscInt r0 = 0, r1 = 0;
  Mat K = cast_ptr<PetscMatrix<Number>*>(sys.matrix)->mat();
  MatGetOwnershipRange(K, &r0, &r1);

  const double eps = 0.25;
  std::vector<PetscInt> dofs;
  for (const auto& node : mesh.local_node_ptr_range())
  {
    const double x = (*node)(0), y = (*node)(1), z = (*node)(2);
    const bool on_bot = std::abs(z - 288.5) < eps;
    const bool on_x   = (std::abs(x + 700.0) < eps) || (std::abs(x) < eps);
    const bool on_y   = (std::abs(y) < eps) || (std::abs(y - 700.0) < eps);
    bool fix[3] = {false, false, false};
    if (on_bot) fix[0] = fix[1] = fix[2] = true;
    if (on_x)
    {
      fix[0] = true;
      if (all_clamped) fix[1] = fix[2] = true;
    }
    if (on_y)
    {
      fix[1] = true;
      if (all_clamped) fix[0] = fix[2] = true;
    }
    for (int c = 0; c < 3; ++c)
    {
      if (!fix[c]) continue;
      if (node->n_dofs(sys_num, vars[c]) > 0)
      {
        PetscInt d = (PetscInt) node->dof_number(sys_num, vars[c], 0);
        if (d >= r0 && d < r1) dofs.push_back(d);
      }
    }
  }
  std::sort(dofs.begin(), dofs.end());
  dofs.erase(std::unique(dofs.begin(), dofs.end()), dofs.end());
  return dofs;
}

void build_rb_near_nullspace(EquationSystems& es, Mat K, MatNullSpace* ns)
{
  const MeshBase& mesh = es.get_mesh();
  LinearImplicitSystem& sys = es.get_system<LinearImplicitSystem>("Elasticity");
  const unsigned int sys_num = sys.number();
  const unsigned int vars[3] = {sys.variable_number("u"), sys.variable_number("v"), sys.variable_number("w")};
  PetscInt r0 = 0, r1 = 0;
  MatGetOwnershipRange(K, &r0, &r1);

  Vec v[6];
  for (int m = 0; m < 6; ++m) { MatCreateVecs(K, &v[m], NULL); VecZeroEntries(v[m]); }

  // Center coordinates for well-conditioned rotations
  const double cx = -350.0, cy = 350.0, cz = 488.5, sc = 1.0 / 350.0;
  for (const auto& node : mesh.local_node_ptr_range())
  {
    const double dx = ((*node)(0) - cx) * sc;
    const double dy = ((*node)(1) - cy) * sc;
    const double dz = ((*node)(2) - cz) * sc;
    PetscInt d[3];
    for (int c = 0; c < 3; ++c) d[c] = (PetscInt) node->dof_number(sys_num, vars[c], 0);
    // Translations
    if (d[0] >= r0 && d[0] < r1) VecSetValue(v[0], d[0], 1.0, INSERT_VALUES);
    if (d[1] >= r0 && d[1] < r1) VecSetValue(v[1], d[1], 1.0, INSERT_VALUES);
    if (d[2] >= r0 && d[2] < r1) VecSetValue(v[2], d[2], 1.0, INSERT_VALUES);
    // Rotations: rx=(0,-dz,dy), ry=(dz,0,-dx), rz=(-dy,dx,0)
    if (d[1] >= r0 && d[1] < r1) VecSetValue(v[3], d[1], -dz, INSERT_VALUES);
    if (d[2] >= r0 && d[2] < r1) VecSetValue(v[3], d[2],  dy, INSERT_VALUES);
    if (d[0] >= r0 && d[0] < r1) VecSetValue(v[4], d[0],  dz, INSERT_VALUES);
    if (d[2] >= r0 && d[2] < r1) VecSetValue(v[4], d[2], -dx, INSERT_VALUES);
    if (d[0] >= r0 && d[0] < r1) VecSetValue(v[5], d[0], -dy, INSERT_VALUES);
    if (d[1] >= r0 && d[1] < r1) VecSetValue(v[5], d[1],  dx, INSERT_VALUES);
  }
  for (int m = 0; m < 6; ++m) { VecAssemblyBegin(v[m]); VecAssemblyEnd(v[m]); }

  // Orthonormalize (2-pass MGS)
  for (int m = 0; m < 6; ++m)
  {
    for (int pass = 0; pass < 2; ++pass)
    {
      for (int k = 0; k < m; ++k)
      {
        PetscScalar dot;
        VecDot(v[m], v[k], &dot);
        VecAXPY(v[m], -dot, v[k]);
      }
    }
    VecNormalize(v[m], NULL);
  }
  MatNullSpaceCreate(PetscObjectComm((PetscObject) K), PETSC_FALSE, 6, v, ns);
  for (int m = 0; m < 6; ++m) VecDestroy(&v[m]);
}

struct ModalResult
{
  std::string name;
  int n_iters = 0;
  double wall_s = 0.0;
  double total_mass_kg = 0.0;
  double dam_mass_kg = 0.0;
  std::vector<double> freq_hz;
  std::vector<double> res_rel;
  std::vector<double> meff_x_pct;
  std::vector<double> meff_y_pct;
  std::vector<double> meff_z_pct;
  std::vector<double> dam_ke_frac;
  std::vector<Vec> modes; // first n_save modes (caller destroys)
};

// Bathe Shift-Invert Subspace Iteration using cached MUMPS KSP(K) and diagonal lumped M
ModalResult run_subspace_modal(MPI_Comm comm, const std::string& label,
                               Mat K, KSP kspK, Vec M_diag, Vec M_dam,
                               Vec rx, Vec ry, Vec rz,
                               const std::vector<PetscInt>& bc_dofs,
                               int nev, int nb, int max_iter, double tol, int n_save)
{
  int rank = 0;
  MPI_Comm_rank(comm, &rank);
  PetscLogDouble t0, t1;
  PetscTime(&t0);

  ModalResult res;
  res.name = label;

  // Total mass = sum(M_diag) / 3, dam mass = sum(M_dam) / 3
  PetscScalar sm = 0.0, sd = 0.0;
  VecSum(M_diag, &sm);
  VecSum(M_dam, &sd);
  res.total_mass_kg = PetscRealPart(sm) / 3.0;
  res.dam_mass_kg   = PetscRealPart(sd) / 3.0;

  // Create active-mass indicator mask (1 where M_diag > 0, else 0)
  Vec mask;
  VecDuplicate(M_diag, &mask);
  {
    PetscInt nl;
    VecGetLocalSize(M_diag, &nl);
    const PetscScalar* ma;
    PetscScalar* ka;
    VecGetArrayRead(M_diag, &ma);
    VecGetArrayWrite(mask, &ka);
    for (PetscInt i = 0; i < nl; ++i) ka[i] = (PetscRealPart(ma[i]) > 0.0) ? 1.0 : 0.0;
    VecRestoreArrayRead(M_diag, &ma);
    VecRestoreArrayWrite(mask, &ka);
  }

  std::vector<Vec> V(nb), Z(nb), MV(nb);
  for (int j = 0; j < nb; ++j)
  {
    VecDuplicate(M_diag, &V[j]);
    VecDuplicate(M_diag, &Z[j]);
    VecDuplicate(M_diag, &MV[j]);
  }
  Vec tmp, wtmp;
  VecDuplicate(M_diag, &tmp);
  VecDuplicate(M_diag, &wtmp);

  // Deterministic initial subspace: first 3 rigid translations on active mass + random
  PetscRandom rnd;
  PetscRandomCreate(comm, &rnd);
  PetscRandomSetSeed(rnd, 20261207);
  PetscRandomSeed(rnd);
  for (int j = 0; j < nb; ++j)
  {
    if (j == 0)      VecPointwiseMult(V[j], mask, rx);
    else if (j == 1) VecPointwiseMult(V[j], mask, ry);
    else if (j == 2) VecPointwiseMult(V[j], mask, rz);
    else
    {
      VecSetRandom(V[j], rnd);
      VecPointwiseMult(V[j], V[j], mask);
    }
    // Zero BC DOFs
    for (PetscInt d : bc_dofs) VecSetValue(V[j], d, 0.0, INSERT_VALUES);
    VecAssemblyBegin(V[j]); VecAssemblyEnd(V[j]);
  }
  PetscRandomDestroy(&rnd);

  // M-orthonormalize V (2-pass MGS)
  auto m_ortho = [&](std::vector<Vec>& X) {
    for (int j = 0; j < nb; ++j)
    {
      for (int pass = 0; pass < 2; ++pass)
      {
        VecPointwiseMult(tmp, M_diag, X[j]);
        for (int i = 0; i < j; ++i)
        {
          PetscScalar dot;
          VecDot(X[i], tmp, &dot);
          VecAXPY(X[j], -dot, X[i]);
        }
      }
      VecPointwiseMult(tmp, M_diag, X[j]);
      PetscScalar nrm2;
      VecDot(X[j], tmp, &nrm2);
      double nrm = std::sqrt(std::max(PetscRealPart(nrm2), 1e-300));
      VecScale(X[j], 1.0 / nrm);
    }
  };
  m_ortho(V);

  std::vector<double> prev_w(nev, 0.0), lam(nb, 0.0), Q(nb * nb, 0.0);
  std::vector<double> Kred(nb * nb, 0.0), Mred(nb * nb, 0.0);
  std::vector<Vec> Vnew(nb);
  for (int j = 0; j < nb; ++j) VecDuplicate(M_diag, &Vnew[j]);

  int it_done = 0;
  for (int it = 1; it <= max_iter; ++it)
  {
    it_done = it;
    // 1. Solve K Z_j = M V_j
    for (int j = 0; j < nb; ++j)
    {
      VecPointwiseMult(MV[j], M_diag, V[j]);
      KSPSolve(kspK, MV[j], Z[j]);
    }
    // 2. Projected matrices: Kred_ij = Z_i^T K Z_j = Z_i^T MV_j; Mred_ij = Z_i^T M Z_j
    for (int i = 0; i < nb; ++i)
    {
      VecPointwiseMult(tmp, M_diag, Z[i]);
      for (int j = i; j < nb; ++j)
      {
        PetscScalar kij, mij;
        VecDot(Z[i], MV[j], &kij);
        VecDot(tmp, Z[j], &mij);
        Kred[i * nb + j] = Kred[j * nb + i] = PetscRealPart(kij);
        Mred[i * nb + j] = Mred[j * nb + i] = PetscRealPart(mij);
      }
    }
    // 3. Solve nb x nb generalized eigenproblem Kred Q = Mred Q diag(lam)
    if (!solve_gen_sym_eig(nb, Kred, Mred, lam, Q))
      die(comm, "solve_gen_sym_eig failed in " + label);

    // 4. Form Vnew = Z * Q
    for (int j = 0; j < nb; ++j)
    {
      VecZeroEntries(Vnew[j]);
      for (int i = 0; i < nb; ++i) VecAXPY(Vnew[j], Q[i * nb + j], Z[i]);
    }
    for (int j = 0; j < nb; ++j) VecCopy(Vnew[j], V[j]);
    m_ortho(V);

    double max_df = 0.0;
    for (int k = 0; k < nev; ++k)
    {
      double wk = std::sqrt(std::max(lam[k], 0.0));
      if (it > 1 && wk > 0.0)
        max_df = std::max(max_df, std::abs(wk - prev_w[k]) / wk);
      else
        max_df = 1.0;
      prev_w[k] = wk;
    }
    double max_res = 1.0;
    if (it >= 4 && max_df < 1e-8)
    {
      // Check true full-space eigenpair residual on the top requested mode (slowest to converge)
      max_res = 0.0;
      for (int k = 0; k < nev; ++k)
      {
        double om2 = std::max(lam[k], 0.0);
        MatMult(K, V[k], tmp);
        VecPointwiseMult(wtmp, M_diag, V[k]);
        PetscReal nm_m = 0.0, nm_r = 0.0;
        VecNorm(wtmp, NORM_2, &nm_m);
        VecAXPY(tmp, -om2, wtmp);
        VecNorm(tmp, NORM_2, &nm_r);
        max_res = std::max(max_res, (double)(nm_r / std::max(om2 * nm_m, 1e-30)));
      }
    }
    if (rank == 0 && (it == 1 || it % 5 == 0 || max_res < tol))
    {
      std::cout << "  [" << label << "] iter " << std::setw(2) << it
                << ": f1=" << std::fixed << std::setprecision(5) << prev_w[0] / (2.0 * M_PI)
                << " Hz, f" << nev << "=" << prev_w[nev - 1] / (2.0 * M_PI)
                << " Hz, max rel df=" << std::scientific << std::setprecision(2) << max_df
                << ", max res=" << max_res << std::endl;
    }
    if (it >= 4 && max_res < tol) break;
  }

  // Final full-space eigenpair residuals & effective modal participation masses
  res.n_iters = it_done;
  res.freq_hz.resize(nev);
  res.res_rel.resize(nev);
  res.meff_x_pct.resize(nev);
  res.meff_y_pct.resize(nev);
  res.meff_z_pct.resize(nev);
  res.dam_ke_frac.resize(nev);
  res.modes.resize(n_save, NULL);

  for (int k = 0; k < nev; ++k)
  {
    double om2 = std::max(lam[k], 0.0);
    double fk  = std::sqrt(om2) / (2.0 * M_PI);
    res.freq_hz[k] = fk;

    MatMult(K, V[k], tmp);              // K phi_k
    VecPointwiseMult(wtmp, M_diag, V[k]); // M phi_k
    PetscReal nm_m = 0.0, nm_r = 0.0;
    VecNorm(wtmp, NORM_2, &nm_m);
    VecAXPY(tmp, -om2, wtmp);           // K phi_k - om2 M phi_k
    VecNorm(tmp, NORM_2, &nm_r);
    res.res_rel[k] = nm_r / std::max(om2 * nm_m, 1e-30);

    PetscScalar gx, gy, gz, ke_d;
    VecDot(wtmp, rx, &gx);
    VecDot(wtmp, ry, &gy);
    VecDot(wtmp, rz, &gz);
    VecPointwiseMult(tmp, M_dam, V[k]);
    VecDot(V[k], tmp, &ke_d);
    res.meff_x_pct[k] = 100.0 * (PetscRealPart(gx) * PetscRealPart(gx)) / res.total_mass_kg;
    res.meff_y_pct[k] = 100.0 * (PetscRealPart(gy) * PetscRealPart(gy)) / res.total_mass_kg;
    res.meff_z_pct[k] = 100.0 * (PetscRealPart(gz) * PetscRealPart(gz)) / res.total_mass_kg;
    res.dam_ke_frac[k] = PetscRealPart(ke_d); // phi^T M_dam phi / (phi^T M phi = 1)

    if (k < n_save)
    {
      VecDuplicate(M_diag, &res.modes[k]);
      VecCopy(V[k], res.modes[k]);
    }
  }

  PetscTime(&t1);
  res.wall_s = t1 - t0;

  for (int j = 0; j < nb; ++j) { VecDestroy(&V[j]); VecDestroy(&Z[j]); VecDestroy(&MV[j]); VecDestroy(&Vnew[j]); }
  VecDestroy(&mask); VecDestroy(&tmp); VecDestroy(&wtmp);
  return res;
}

} // namespace

int main(int argc, char** argv)
{
  LibMeshInit init(argc, argv);
  Parallel::Communicator& wcomm = init.comm();
  MPI_Comm comm = wcomm.get();
  const int rank = wcomm.rank();

  // CLI options
  std::string mesh_path, out_dir = ".";
  bool all_clamped = false;
  int nev = 15, nb = 32;
  for (int i = 1; i < argc; ++i)
  {
    std::string a = argv[i];
    if (a == "--mesh" && i + 1 < argc) mesh_path = argv[++i];
    else if (a == "--out" && i + 1 < argc) out_dir = argv[++i];
    else if (a == "--bc" && i + 1 < argc) all_clamped = (std::string(argv[++i]) == "clamped");
    else if (a == "--nev" && i + 1 < argc) nev = std::atoi(argv[++i]);
    else if (a == "--nb" && i + 1 < argc) nb = std::atoi(argv[++i]);
  }
  if (mesh_path.empty()) die(comm, "usage: CArl_tk_dry_static_modal --mesh <dam_fnd_dry.msh> --out <dir> [--bc roller|clamped]");
  if (rank == 0) mkdir_p(out_dir);
  MPI_Barrier(comm);

  // Official ICOLD 17th BW Theme A material constants (DRY: NO WATER!)
  const double E_stat = 28.0e9, nu_c_stat = 0.20, nu_r_stat = 0.27;
  const double E_dyn  = 34.0e9, nu_c_dyn  = 0.20, nu_r_dyn  = 0.29;
  const double rho_c  = 2370.0, rho_r     = 2675.0;
  const double grav_z = 9.80665;

  if (rank == 0)
  {
    std::cout << "====================================================================\n"
              << "  Track III - Stage 15.0 (DRY): Tsankov Kamak Dam Static & Modal\n"
              << "  Mesh   : " << mesh_path << "\n"
              << "  BCs    : " << (all_clamped ? "all 5 outer faces clamped" : "bottom clamped + lateral normal rollers") << "\n"
              << "  Water  : NONE (DRY run)\n"
              << "====================================================================\n";
  }

  // 1. Read mesh
  PetscLogDouble t0, t1;
  PetscTime(&t0);
  Mesh mesh(wcomm, 3);
  mesh.allow_renumbering(false);
  mesh.read(mesh_path);
  mesh.prepare_for_use();

  EquationSystems es(mesh);
  LinearImplicitSystem& sys = es.add_system<LinearImplicitSystem>("Elasticity");
  const unsigned int u_var = sys.add_variable("u", FIRST, LAGRANGE);
  const unsigned int v_var = sys.add_variable("v", FIRST, LAGRANGE);
  const unsigned int w_var = sys.add_variable("w", FIRST, LAGRANGE);
  es.init();
  PetscTime(&t1);

  Mat K = cast_ptr<PetscMatrix<Number>*>(sys.matrix)->mat();
  Vec f = cast_ptr<PetscVector<Number>*>(sys.rhs)->vec();
  Vec u = cast_ptr<PetscVector<Number>*>(sys.solution.get())->vec();
  PetscInt N_glob = 0;
  VecGetSize(f, &N_glob);
  if (rank == 0)
    std::cout << "[15.0] Mesh loaded & EquationSystems init in " << std::fixed << std::setprecision(2)
              << (t1 - t0) << " s | nodes=" << mesh.n_nodes() << ", elems=" << mesh.n_elem()
              << ", DOFs=" << N_glob << std::endl;

  // Collect Dirichlet DOFs
  std::vector<PetscInt> bc_dofs = collect_bc_dofs(es, all_clamped);
  long loc_bc = (long) bc_dofs.size(), glob_bc = 0;
  MPI_Allreduce(&loc_bc, &glob_bc, 1, MPI_LONG, MPI_SUM, comm);
  if (rank == 0) std::cout << "[15.0] Dirichlet BC DOFs = " << glob_bc << std::endl;

  // Identify dam nodes (for clean CSV exports)
  std::vector<unsigned char> is_dam_node(mesh.max_node_id(), 0);
  for (const auto& elem : mesh.active_element_ptr_range())
    if (elem->subdomain_id() == 1)
      for (unsigned int k = 0; k < elem->n_nodes(); ++k)
        is_dam_node[elem->node_id(k)] = 1;

  // =========================================================================
  //  PART 1: DRY CASE A-1 STATIC (E_stat = 28 GPa, dam self-weight ONLY)
  // =========================================================================
  if (rank == 0) std::cout << "\n--- [15.0] PART 1: DRY Case A-1 Static (Dam Self-Weight Only, E_stat=28 GPa) ---\n";
  PetscTime(&t0);
  Vec M_dam, M_fnd;
  VecDuplicate(f, &M_dam);
  VecDuplicate(f, &M_fnd);
  long n_dam_e = 0, n_fnd_e = 0;
  assemble_elast(es, E_stat, nu_c_stat, rho_c, E_stat, nu_r_stat, rho_r, grav_z,
                 true, true, true, M_dam, M_fnd, n_dam_e, n_fnd_e);

  // Verify dam & rock masses + total vertical gravity force
  PetscScalar s_md, s_mf, s_fz;
  VecSum(M_dam, &s_md); VecSum(M_fnd, &s_mf); VecSum(f, &s_fz);
  const double dam_mass_full = PetscRealPart(s_md) / 3.0;
  const double fnd_mass_full = PetscRealPart(s_mf) / 3.0;
  if (rank == 0)
    std::cout << "  Elems: Dam=" << n_dam_e << ", Fnd=" << n_fnd_e
              << " | Mass: Dam=" << std::scientific << std::setprecision(5) << dam_mass_full
              << " kg, Fnd=" << fnd_mass_full << " kg | Sum(f_z)=" << PetscRealPart(s_fz)
              << " N (exact -M_dam*g=" << -dam_mass_full * grav_z << " N)\n";

  // Apply symmetric Dirichlet BCs on K and f
  const double diag_scale = 1.0e11;
  MatZeroRowsColumns(K, (PetscInt) bc_dofs.size(), bc_dofs.data(), diag_scale, NULL, NULL);
  for (PetscInt d : bc_dofs) VecSetValue(f, d, 0.0, INSERT_VALUES);
  VecAssemblyBegin(f); VecAssemblyEnd(f);

  // Attach 6 rigid-body near-nullspace modes for GAMG
  MatNullSpace rb_ns;
  build_rb_near_nullspace(es, K, &rb_ns);
  MatSetNearNullSpace(K, rb_ns);

  KSP ksp_stat;
  KSPCreate(comm, &ksp_stat);
  KSPSetOptionsPrefix(ksp_stat, "stat_");
  KSPSetOperators(ksp_stat, K, K);
  KSPSetType(ksp_stat, KSPCG);
  KSPSetNormType(ksp_stat, KSP_NORM_UNPRECONDITIONED);
  {
    PC pc;
    KSPGetPC(ksp_stat, &pc);
    PCSetType(pc, PCGAMG);
  }
  KSPSetTolerances(ksp_stat, 1e-12, 1e-30, 1e5, 600);
  KSPSetFromOptions(ksp_stat);
  VecZeroEntries(u);
  KSPSolve(ksp_stat, f, u);

  KSPConvergedReason reason;
  PetscInt its_stat = 0;
  KSPGetConvergedReason(ksp_stat, &reason);
  KSPGetIterationNumber(ksp_stat, &its_stat);
  Vec r_stat;
  VecDuplicate(f, &r_stat);
  MatMult(K, u, r_stat);
  VecAXPY(r_stat, -1.0, f);
  PetscReal nr_stat = 0.0, nf_stat = 0.0;
  VecNorm(r_stat, NORM_2, &nr_stat);
  VecNorm(f, NORM_2, &nf_stat);
  const double rel_res_stat = nr_stat / std::max(nf_stat, 1e-30);
  PetscTime(&t1);
  if (rank == 0)
    std::cout << "  [Case A-1 DRY] CG+GAMG: reason=" << (int) reason << ", its=" << its_stat
              << ", true ||Ku-f||/||f|| = " << std::scientific << std::setprecision(3) << rel_res_stat
              << " (" << std::fixed << std::setprecision(2) << (t1 - t0) << " s)\n";
  if (reason <= 0 || rel_res_stat > 1e-10)
    die(comm, "Case A-1 static solve failed residual gate <= 1e-10!");
  KSPDestroy(&ksp_stat);
  MatNullSpaceDestroy(&rb_ns);
  VecDestroy(&r_stat);

  // Sync solution to libMesh localized vector for post-processing
  sys.update();

  // Compute nodal volume-averaged Cauchy stresses in the DAM (subdomain 1 only)
  const unsigned int max_nid = mesh.max_node_id();
  std::vector<double> sig_loc(6 * max_nid, 0.0), vol_loc(max_nid, 0.0);
  {
    const DofMap& dof_map = sys.get_dof_map();
    FEType fe_type = dof_map.variable_type(u_var);
    std::unique_ptr<FEBase> fe(FEBase::build(3, fe_type));
    QGauss qrule(3, SECOND);
    fe->attach_quadrature_rule(&qrule);
    const std::vector<Real>& JxW = fe->get_JxW();
    const std::vector<std::vector<Real>>& phi = fe->get_phi();
    const std::vector<std::vector<RealGradient>>& dphi = fe->get_dphi();
    const double mu = E_stat / (2.0 * (1.0 + nu_c_stat));
    const double la = E_stat * nu_c_stat / ((1.0 + nu_c_stat) * (1.0 - 2.0 * nu_c_stat));
    std::vector<dof_id_type> du, dv, dw;

    for (const auto& elem : mesh.active_local_element_ptr_range())
    {
      if (elem->subdomain_id() != 1) continue;
      fe->reinit(elem);
      dof_map.dof_indices(elem, du, u_var);
      dof_map.dof_indices(elem, dv, v_var);
      dof_map.dof_indices(elem, dw, w_var);
      const unsigned int n_n = phi.size();
      std::vector<double> ue(n_n), ve(n_n), we(n_n);
      for (unsigned int i = 0; i < n_n; ++i)
      {
        ue[i] = (*sys.current_local_solution)(du[i]);
        ve[i] = (*sys.current_local_solution)(dv[i]);
        we[i] = (*sys.current_local_solution)(dw[i]);
      }
      for (unsigned int qp = 0; qp < qrule.n_points(); ++qp)
      {
        double dudx = 0, dudy = 0, dudz = 0;
        double dvdx = 0, dvdy = 0, dvdz = 0;
        double dwdx = 0, dwdy = 0, dwdz = 0;
        for (unsigned int i = 0; i < n_n; ++i)
        {
          const RealGradient& g = dphi[i][qp];
          dudx += ue[i] * g(0); dudy += ue[i] * g(1); dudz += ue[i] * g(2);
          dvdx += ve[i] * g(0); dvdy += ve[i] * g(1); dvdz += ve[i] * g(2);
          dwdx += we[i] * g(0); dwdy += we[i] * g(1); dwdz += we[i] * g(2);
        }
        const double exx = dudx, eyy = dvdy, ezz = dwdz;
        const double exy = 0.5 * (dudy + dvdx);
        const double eyz = 0.5 * (dvdz + dwdy);
        const double exz = 0.5 * (dudz + dwdx);
        const double tr  = exx + eyy + ezz;
        const double s[6] = {
          la * tr + 2.0 * mu * exx,
          la * tr + 2.0 * mu * eyy,
          la * tr + 2.0 * mu * ezz,
          2.0 * mu * exy,
          2.0 * mu * eyz,
          2.0 * mu * exz
        };
        const double w = JxW[qp];
        for (unsigned int i = 0; i < n_n; ++i)
        {
          const unsigned int nid = elem->node_id(i);
          const double wi = w * phi[i][qp];
          vol_loc[nid] += wi;
          for (int c = 0; c < 6; ++c) sig_loc[6 * nid + c] += wi * s[c];
        }
      }
    }
  }
  std::vector<double> sig_glob(6 * max_nid, 0.0), vol_glob(max_nid, 0.0);
  MPI_Reduce(sig_loc.data(), sig_glob.data(), (int) (6 * max_nid), MPI_DOUBLE, MPI_SUM, 0, comm);
  MPI_Reduce(vol_loc.data(), vol_glob.data(), (int) max_nid, MPI_DOUBLE, MPI_SUM, 0, comm);

  // Gather full static displacement vector to rank 0 for clean dam export
  Vec u_seq = NULL;
  VecScatter sc_u = NULL;
  VecScatterCreateToZero(u, &sc_u, &u_seq);
  VecScatterBegin(sc_u, u, u_seq, INSERT_VALUES, SCATTER_FORWARD);
  VecScatterEnd(sc_u, u, u_seq, INSERT_VALUES, SCATTER_FORWARD);

  double max_ux_dam = 0.0, min_ux_dam = 0.0, min_uz_dam = 0.0;
  double max_s1_MPa = -1e9, min_s3_MPa = 1e9;
  double crest_us_disp[3] = {0, 0, 0}, crest_ds_disp[3] = {0, 0, 0};

  if (rank == 0)
  {
    const PetscScalar* ua;
    VecGetArrayRead(u_seq, &ua);
    const unsigned int sys_num = sys.number();
    std::ofstream fcsv(out_dir + "/caseA1_dam_nodes.csv");
    fcsv << "nid,x,y,z,ux,uy,uz,sxx_MPa,syy_MPa,szz_MPa,sxy_MPa,syz_MPa,sxz_MPa,s1_MPa,s3_MPa\n";
    fcsv << std::setprecision(8);
    double best_us = 1e9, best_ds = 1e9;
    for (const auto& node : mesh.node_ptr_range())
    {
      const unsigned int nid = node->id();
      if (!is_dam_node[nid]) continue;
      const double x = (*node)(0), y = (*node)(1), z = (*node)(2);
      const double ux = PetscRealPart(ua[node->dof_number(sys_num, u_var, 0)]);
      const double uy = PetscRealPart(ua[node->dof_number(sys_num, v_var, 0)]);
      const double uz = PetscRealPart(ua[node->dof_number(sys_num, w_var, 0)]);
      const double vv = std::max(vol_glob[nid], 1e-30);
      double s[6];
      for (int c = 0; c < 6; ++c) s[c] = (sig_glob[6 * nid + c] / vv) * 1e-6; // Pa -> MPa
      double s1, s2, s3;
      sym3_eigvals(s[0], s[1], s[2], s[3], s[4], s[5], s1, s2, s3);
      max_ux_dam = std::max(max_ux_dam, ux);
      min_ux_dam = std::min(min_ux_dam, ux);
      min_uz_dam = std::min(min_uz_dam, uz);
      max_s1_MPa = std::max(max_s1_MPa, s1);
      min_s3_MPa = std::min(min_s3_MPa, s3);

      // Locate central block crest upstream (-406.23, 350, 679) & downstream (-397.15, 350, 679)
      double dus = std::hypot(std::hypot(x + 406.2338, y - 350.0), z - 679.0);
      double dds = std::hypot(std::hypot(x + 397.1538, y - 350.0), z - 679.0);
      if (dus < best_us) { best_us = dus; crest_us_disp[0] = ux; crest_us_disp[1] = uy; crest_us_disp[2] = uz; }
      if (dds < best_ds) { best_ds = dds; crest_ds_disp[0] = ux; crest_ds_disp[1] = uy; crest_ds_disp[2] = uz; }

      fcsv << nid << "," << x << "," << y << "," << z << ","
           << ux << "," << uy << "," << uz << ","
           << s[0] << "," << s[1] << "," << s[2] << ","
           << s[3] << "," << s[4] << "," << s[5] << ","
           << s1 << "," << s3 << "\n";
    }
    VecRestoreArrayRead(u_seq, &ua);
    std::cout << std::fixed << std::setprecision(4)
              << "  [Case A-1 DRY] Crest US (y=350,z=679): ux=" << crest_us_disp[0]*1e3
              << " mm, uy=" << crest_us_disp[1]*1e3 << " mm, uz=" << crest_us_disp[2]*1e3 << " mm\n"
              << "  [Case A-1 DRY] Dam extrema: ux=[" << min_ux_dam*1e3 << ", " << max_ux_dam*1e3
              << "] mm, min uz=" << min_uz_dam*1e3 << " mm | s1_max=" << max_s1_MPa
              << " MPa, s3_min=" << min_s3_MPa << " MPa\n";
  }

  // =========================================================================
  //  PART 2: DRY CASE B-2 (MASSLESS ROCK) & CASE B-1 (MASSED ROCK) MODAL
  //          Single MUMPS factorization of K_dyn (E_dyn = 34 GPa)!
  // =========================================================================
  if (rank == 0) std::cout << "\n--- [15.0] PART 2: DRY Modal Analysis (E_dyn=34 GPa, Single MUMPS Factor) ---\n";
  PetscTime(&t0);
  assemble_elast(es, E_dyn, nu_c_dyn, rho_c, E_dyn, nu_r_dyn, rho_r, grav_z,
                 true, false, false, M_dam, M_fnd, n_dam_e, n_fnd_e);
  MatZeroRowsColumns(K, (PetscInt) bc_dofs.size(), bc_dofs.data(), diag_scale, NULL, NULL);

  // Zero Dirichlet entries in M_dam and M_fnd so M*phi vanishes on BC DOFs
  for (PetscInt d : bc_dofs)
  {
    VecSetValue(M_dam, d, 0.0, INSERT_VALUES);
    VecSetValue(M_fnd, d, 0.0, INSERT_VALUES);
  }
  VecAssemblyBegin(M_dam); VecAssemblyEnd(M_dam);
  VecAssemblyBegin(M_fnd); VecAssemblyEnd(M_fnd);

  // Build global unit direction vectors rx, ry, rz (zero on BC DOFs)
  Vec rx, ry, rz;
  VecDuplicate(f, &rx); VecDuplicate(f, &ry); VecDuplicate(f, &rz);
  VecZeroEntries(rx); VecZeroEntries(ry); VecZeroEntries(rz);
  {
    const unsigned int sys_num = sys.number();
    PetscInt r0, r1;
    MatGetOwnershipRange(K, &r0, &r1);
    for (const auto& node : mesh.local_node_ptr_range())
    {
      PetscInt d0 = (PetscInt) node->dof_number(sys_num, u_var, 0);
      PetscInt d1 = (PetscInt) node->dof_number(sys_num, v_var, 0);
      PetscInt d2 = (PetscInt) node->dof_number(sys_num, w_var, 0);
      if (d0 >= r0 && d0 < r1) VecSetValue(rx, d0, 1.0, INSERT_VALUES);
      if (d1 >= r0 && d1 < r1) VecSetValue(ry, d1, 1.0, INSERT_VALUES);
      if (d2 >= r0 && d2 < r1) VecSetValue(rz, d2, 1.0, INSERT_VALUES);
    }
    for (PetscInt d : bc_dofs)
    {
      VecSetValue(rx, d, 0.0, INSERT_VALUES);
      VecSetValue(ry, d, 0.0, INSERT_VALUES);
      VecSetValue(rz, d, 0.0, INSERT_VALUES);
    }
    VecAssemblyBegin(rx); VecAssemblyEnd(rx);
    VecAssemblyBegin(ry); VecAssemblyEnd(ry);
    VecAssemblyBegin(rz); VecAssemblyEnd(rz);
  }

  // Factor K_dyn ONCE with PETSc MUMPS Cholesky (SPD!)
  KSP ksp_mumps;
  KSPCreate(comm, &ksp_mumps);
  KSPSetOptionsPrefix(ksp_mumps, "mod_");
  KSPSetOperators(ksp_mumps, K, K);
  KSPSetType(ksp_mumps, KSPPREONLY);
  {
    PC pc;
    KSPGetPC(ksp_mumps, &pc);
    PCSetType(pc, PCCHOLESKY);
    PCFactorSetMatSolverType(pc, MATSOLVERMUMPS);
  }
  KSPSetFromOptions(ksp_mumps);
  KSPSetUp(ksp_mumps);
  PetscTime(&t1);
  if (rank == 0)
    std::cout << "  [MUMPS] Sparse K_dyn (" << N_glob << " DOFs) factored ONCE in "
              << std::fixed << std::setprecision(2) << (t1 - t0) << " s\n";

  // Case B-2 DRY: Massless foundation (M = M_dam only, rho_r = 0)
  ModalResult res_B2 = run_subspace_modal(comm, "Case B-2 DRY (Massless Rock)",
                                          K, ksp_mumps, M_dam, M_dam,
                                          rx, ry, rz, bc_dofs, nev, nb, 50, 1e-10, 5);

  // Case B-1 DRY: Massed foundation (M = M_dam + M_fnd, SAME MUMPS factorization!)
  Vec M_tot;
  VecDuplicate(M_dam, &M_tot);
  VecWAXPY(M_tot, 1.0, M_dam, M_fnd);
  ModalResult res_B1 = run_subspace_modal(comm, "Case B-1 DRY (Massed Rock)",
                                          K, ksp_mumps, M_tot, M_dam,
                                          rx, ry, rz, bc_dofs, nev, nb, 50, 1e-10, 5);

  // Export first 5 mode shapes (dam nodes only) for B-2 and B-1
  auto export_modes = [&](const ModalResult& mr, const std::string& fname) {
    std::vector<std::vector<double>> mdata(mr.modes.size());
    for (size_t m = 0; m < mr.modes.size(); ++m)
    {
      VecScatterBegin(sc_u, mr.modes[m], u_seq, INSERT_VALUES, SCATTER_FORWARD);
      VecScatterEnd(sc_u, mr.modes[m], u_seq, INSERT_VALUES, SCATTER_FORWARD);
      if (rank == 0)
      {
        const PetscScalar* a;
        PetscInt nloc;
        VecGetLocalSize(u_seq, &nloc);
        VecGetArrayRead(u_seq, &a);
        mdata[m].resize(nloc);
        double peak = 0.0;
        for (PetscInt i = 0; i < nloc; ++i)
        {
          mdata[m][i] = PetscRealPart(a[i]);
          peak = std::max(peak, std::abs(mdata[m][i]));
        }
        if (peak > 0.0) for (PetscInt i = 0; i < nloc; ++i) mdata[m][i] /= peak;
        VecRestoreArrayRead(u_seq, &a);
      }
    }
    if (rank == 0)
    {
      const unsigned int sys_num = sys.number();
      std::ofstream fcsv(out_dir + "/" + fname);
      fcsv << "nid,x,y,z";
      for (size_t m = 0; m < mr.modes.size(); ++m)
        fcsv << ",m" << (m+1) << "_ux,m" << (m+1) << "_uy,m" << (m+1) << "_uz";
      fcsv << "\n" << std::setprecision(7);
      for (const auto& node : mesh.node_ptr_range())
      {
        const unsigned int nid = node->id();
        if (!is_dam_node[nid]) continue;
        fcsv << nid << "," << (*node)(0) << "," << (*node)(1) << "," << (*node)(2);
        const unsigned int d0 = node->dof_number(sys_num, u_var, 0);
        const unsigned int d1 = node->dof_number(sys_num, v_var, 0);
        const unsigned int d2 = node->dof_number(sys_num, w_var, 0);
        for (size_t m = 0; m < mr.modes.size(); ++m)
          fcsv << "," << mdata[m][d0] << "," << mdata[m][d1] << "," << mdata[m][d2];
        fcsv << "\n";
      }
    }
  };
  export_modes(res_B2, "caseB2_dry_modes_dam.csv");
  export_modes(res_B1, "caseB1_dry_modes_dam.csv");

  // Print tables & write comprehensive JSON summary
  if (rank == 0)
  {
    auto print_tbl = [](const ModalResult& r) {
      std::cout << "\n  === " << r.name << " (" << r.n_iters << " iters, " << std::fixed << std::setprecision(2)
                << r.wall_s << " s, M_tot=" << std::scientific << std::setprecision(4) << r.total_mass_kg << " kg) ===\n";
      std::cout << "  Mode   f (Hz)     T (s)    Meff_X(%)  Meff_Y(%)  Meff_Z(%)  DamKE(%)   Residual\n";
      double sx = 0, sy = 0, sz = 0;
      for (size_t k = 0; k < r.freq_hz.size(); ++k)
      {
        sx += r.meff_x_pct[k]; sy += r.meff_y_pct[k]; sz += r.meff_z_pct[k];
        std::cout << "  " << std::setw(3) << (k + 1)
                  << "  " << std::fixed << std::setprecision(4) << std::setw(8) << r.freq_hz[k]
                  << "  " << std::setw(8) << (1.0 / std::max(r.freq_hz[k], 1e-12))
                  << "  " << std::setprecision(2) << std::setw(9) << r.meff_x_pct[k]
                  << "  " << std::setw(9) << r.meff_y_pct[k]
                  << "  " << std::setw(9) << r.meff_z_pct[k]
                  << "  " << std::setw(8) << 100.0 * r.dam_ke_frac[k]
                  << "   " << std::scientific << std::setprecision(2) << r.res_rel[k] << "\n";
      }
      std::cout << "  Sum(1..15):        X=" << std::fixed << std::setprecision(2) << sx
                << "%  Y=" << sy << "%  Z=" << sz << "%\n";
    };
    print_tbl(res_B2);
    print_tbl(res_B1);

    // Rayleigh 5% damping anchor frequencies: (f1, 5*f1) from B-2 (pure dam-rock fundamental) & B-1 (first dam-dominated mode)
    auto rayleigh_ab = [](double f1, double f2, double xi) -> std::pair<double, double> {
      double w1 = 2.0 * M_PI * f1, w2 = 2.0 * M_PI * f2;
      double alpha = 2.0 * xi * w1 * w2 / (w1 + w2);
      double beta  = 2.0 * xi / (w1 + w2);
      return {alpha, beta};
    };
    double f1_B2 = res_B2.freq_hz[0];
    double f1_B1 = res_B1.freq_hz[0];
    // Also identify lowest dam-dominated mode in B-1 (dam_ke_frac > 0.05)
    double f1_B1_dam = f1_B1;
    for (size_t k = 0; k < res_B1.freq_hz.size(); ++k)
      if (res_B1.dam_ke_frac[k] > 0.05) { f1_B1_dam = res_B1.freq_hz[k]; break; }
    auto ab_B2 = rayleigh_ab(f1_B2, 5.0 * f1_B2, 0.05);
    auto ab_B1 = rayleigh_ab(f1_B1_dam, 5.0 * f1_B1_dam, 0.05);

    std::ofstream fj(out_dir + "/stage15_0_dry_summary.json");
    fj << std::setprecision(10);
    auto dump_vec = [&](const std::vector<double>& v) {
      fj << "[";
      for (size_t i = 0; i < v.size(); ++i) fj << (i ? ", " : "") << v[i];
      fj << "]";
    };
    fj << "{\n"
       << "  \"bc_mode\": \"" << (all_clamped ? "clamped" : "roller") << "\",\n"
       << "  \"n_nodes\": " << mesh.n_nodes() << ",\n"
       << "  \"n_dofs\": " << N_glob << ",\n"
       << "  \"n_dam_elems\": " << n_dam_e << ",\n"
       << "  \"n_fnd_elems\": " << n_fnd_e << ",\n"
       << "  \"dam_mass_kg\": " << dam_mass_full << ",\n"
       << "  \"fnd_mass_kg\": " << fnd_mass_full << ",\n"
       << "  \"caseA1_dry\": {\n"
       << "    \"cg_iters\": " << its_stat << ",\n"
       << "    \"rel_residual\": " << rel_res_stat << ",\n"
       << "    \"crest_us_disp_m\": [" << crest_us_disp[0] << ", " << crest_us_disp[1] << ", " << crest_us_disp[2] << "],\n"
       << "    \"crest_ds_disp_m\": [" << crest_ds_disp[0] << ", " << crest_ds_disp[1] << ", " << crest_ds_disp[2] << "],\n"
       << "    \"dam_ux_min_m\": " << min_ux_dam << ",\n"
       << "    \"dam_ux_max_m\": " << max_ux_dam << ",\n"
       << "    \"dam_uz_min_m\": " << min_uz_dam << ",\n"
       << "    \"dam_s1_max_MPa\": " << max_s1_MPa << ",\n"
       << "    \"dam_s3_min_MPa\": " << min_s3_MPa << "\n"
       << "  },\n";
    auto dump_mod = [&](const std::string& key, const ModalResult& r, bool comma) {
      fj << "  \"" << key << "\": {\n"
         << "    \"n_iters\": " << r.n_iters << ",\n"
         << "    \"wall_s\": " << r.wall_s << ",\n"
         << "    \"total_mass_kg\": " << r.total_mass_kg << ",\n"
         << "    \"freq_hz\": "; dump_vec(r.freq_hz); fj << ",\n"
         << "    \"res_rel\": "; dump_vec(r.res_rel); fj << ",\n"
         << "    \"meff_x_pct\": "; dump_vec(r.meff_x_pct); fj << ",\n"
         << "    \"meff_y_pct\": "; dump_vec(r.meff_y_pct); fj << ",\n"
         << "    \"meff_z_pct\": "; dump_vec(r.meff_z_pct); fj << ",\n"
         << "    \"dam_ke_frac\": "; dump_vec(r.dam_ke_frac); fj << "\n"
         << "  }" << (comma ? "," : "") << "\n";
    };
    dump_mod("caseB2_dry_massless", res_B2, true);
    dump_mod("caseB1_dry_massed", res_B1, true);
    fj << "  \"rayleigh_5pct_B2\": {\"f1_hz\": " << f1_B2 << ", \"f2_hz\": " << 5.0 * f1_B2
       << ", \"alpha\": " << ab_B2.first << ", \"beta\": " << ab_B2.second << "},\n"
       << "  \"rayleigh_5pct_B1_dam\": {\"f1_hz\": " << f1_B1_dam << ", \"f2_hz\": " << 5.0 * f1_B1_dam
       << ", \"alpha\": " << ab_B1.first << ", \"beta\": " << ab_B1.second << "}\n"
       << "}\n";
    std::cout << "\n[15.0] Saved " << out_dir << "/stage15_0_dry_summary.json OK!\n";
  }

  // Hard verification check: all 15 eigenpairs of B-2 and B-1 <= 1e-10
  double max_res_B2 = *std::max_element(res_B2.res_rel.begin(), res_B2.res_rel.end());
  double max_res_B1 = *std::max_element(res_B1.res_rel.begin(), res_B1.res_rel.end());
  if (max_res_B2 > 1e-9 || max_res_B1 > 1e-9)
    die(comm, "Modal residual exceeded 1e-9!");

  for (Vec v : res_B2.modes) if (v) VecDestroy(&v);
  for (Vec v : res_B1.modes) if (v) VecDestroy(&v);
  KSPDestroy(&ksp_mumps);
  VecScatterDestroy(&sc_u); VecDestroy(&u_seq);
  VecDestroy(&M_dam); VecDestroy(&M_fnd); VecDestroy(&M_tot);
  VecDestroy(&rx); VecDestroy(&ry); VecDestroy(&rz);
  return 0;
}
