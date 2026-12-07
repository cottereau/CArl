/*
 *  CArl_PH_persistent_mf.cpp
 *
 *  Time-PH (Prakash-Hjelmstad, romain-Time-PH-clean formulation) coupled loop
 *  in ONE process, with a MATRIX-FREE interface solve:
 *
 *      H Lambda^m = r = C_A v_A,free - C_B v_B,free
 *      H p = C_A R_A (C_A^T p) + C_B R_B (C_B^T p)            (never formed)
 *
 *    R_A f = gamma_A dT Mtilde_A^-1 f       (one implicit step from rest,
 *                                            A factorised once: MUMPS Cholesky)
 *    R_B f = terminal velocity of m explicit steps of B from rest under the
 *            ramp (j/m) f, run on the exact m-hop halo of the band: BFS of
 *            depth m on |K_B| (+|D_B|) from the columns of C_B.  With a
 *            diagonal Mtilde_B this is the exact domain of dependence, so the
 *            result equals full-B stepping and its cost does not grow with B.
 *
 *  Interface CG (prefix h_, default KSPCG; -h_ksp_type fcg for an inexact A):
 *    - preconditioner (-ph_pc sparse|jacobi|none, default sparse):
 *        P = gA dT C_A D_A^-1 C_A^T + gB dt (m+1)/2 C_B D_B^-1 C_B^T
 *        D_A = diag(Mtilde_A) (-ph_pc_A diag) or lumped M_A (-ph_pc_A lump),
 *        D_B = diag(Mtilde_B); P is mediator-sized and sparse, solved by an
 *        inner KSP (prefix php_, default preonly + MUMPS Cholesky);
 *    - warm start x0 = 2 Lambda^0 - Lambda^-1, with H x0 = 2 b^0 - b^-1 known;
 *    - recycling: H-orthonormal (W, HW), k <= -ph_recycle (default 40), the
 *      initial guess is projected on span(W); each solution increment is
 *      H-orthogonalised (MGS, twice) and added with an exact H product (one
 *      per step), unless d'Hd <= -ph_recycle_tol (1e-10) Lambda'b (noise).
 *      CG always runs: the warm-start residual is an estimate only.
 *
 *  Implicit-B control: if Mtilde_B is not diagonal (consistent mass, beta_B >
 *  0) B's steps use a cached MUMPS factorisation (prefix b_) and no halo.
 *
 *  Checks at start-up: Mtilde_B diagonal or not, halo R_B == full-B R_B on a random
 *  vector, symmetry p'Hq vs q'Hp, and (-ph_check_dense <H.petscmat>) the
 *  matrix-free H against the assembled one.
 *
 *  Usage (from the CArl build directory, like the other CArl_dyn tools):
 *    srun -n N CArl_PH_persistent_mf -i <05_dyn_solver deck> -o <out dir>
 *         [-ph_steps N] [-ph_rtol 1e-11] [-ph_pc sparse] [-ph_pc_A diag]
 *         [-ph_recycle 40] [-ph_halo 1] [-ph_check_dense H.petscmat]
 *  Writes <out>/results/{disp,speed}_{A,B}_<n m>.petscvec, <out>/ph_gap.dat
 *  (step gap |C_A v_A|) and <out>/ph_cg.dat (per-step CG statistics).
 *
 *  Explicit A with its own sub-cycle (case 14, see ph_explicit_model.h):
 *    -ph_A explicit -ph_mA <mA>   A takes mA central-difference steps of dT/mA
 *         per coarse step (NewmarkParametersA: deltat = dT, beta = 0); FREE
 *         carries -(1-j/mA) C_A^T Lambda^0, CORRECT the halo ramp of Lambda^m,
 *         H_A = C_A R_A C_A^T by the same halo ramp (checked vs full A).
 *    -ph_hf_file <H_A>  precomputed H_A (HB_MAGIC or .petscmat), live-checked
 *    -ph_dump_hf <out>  with -ph_pc exact_p0: write the dense H_A it computes
 *    -ph_hf_blk 128     columns per dense ramp block
 *    -ph_out_every N    write {disp,speed} vectors every N coarse steps (default 1, 0 never)
 *    -ph_g5_every N     every N steps replay A's step as one sub-cycle under the
 *         total interface force, compare with FREE + correction (ph_g5.dat)
 *    writes <out>/ph_energy_A.dat (E_A kin/pot and the cumulative source work)
 *  ForcePrepareMethod SparseSeries: f_A(t) = S g(t) (SourceMatrixA, SourceSeriesA,
 *    SourceDtA in ForcePrepareParams), evaluated only on the series grid.
 */

#include "CArl_loop_dyn.h"
#include "carl_loop_dyn_force_parser.h"
#include <sys/stat.h>
#include <cerrno>
#include <cstdint>
namespace {
// mkdir -p without fork(): std::system() is unreliable inside MPI ranks (Cray MPICH)
bool mkdir_p(const std::string& path)
{
  std::string cur;
  for (size_t i = 0; i <= path.size(); ++i)
  {
    if (i == path.size() || (path[i] == '/' && i > 0))
    {
      cur = path.substr(0, i);
      if (::mkdir(cur.c_str(), 0755) != 0 && errno != EEXIST) return false;
    }
  }
  struct stat st;
  return ::stat(path.c_str(), &st) == 0 && S_ISDIR(st.st_mode);
}
}
#include <petscksp.h>
#include <petsctime.h>
#include <deque>

namespace
{
MPI_Comm g_comm;
int g_rank = 0;

void die(const std::string& msg)
{
  if (g_rank == 0) std::cerr << "[PH-mf] ERROR: " << msg << std::endl;
  MPI_Abort(MPI_COMM_WORLD, 3);
}

bool exists(const std::string& p)
{
  std::FILE* f = std::fopen(p.c_str(), "r");
  if (!f) return false;
  std::fclose(f);
  return true;
}

Mat load_mat(const std::string& p)
{
  Mat A;
  MatCreate(g_comm, &A);
  carl::read_PETSC_matrix(A, p, g_comm);
  return A;
}

Vec load_vec(const std::string& p)
{
  Vec v;
  VecCreate(g_comm, &v);
  carl::read_PETSC_vector(v, p, g_comm);
  return v;
}

// ---------------------------------------------------------------- series
struct Series
{
  std::vector<double> t, v;
  std::string name;
  void read(const std::string& p)
  {
    name = p;
    std::ifstream f(p);
    if (!f) die("cannot read time series " + p);
    double a, b;
    std::string line;
    while (std::getline(f, line))
    {
      std::istringstream ss(line);
      if (ss >> a >> b) { t.push_back(a); v.push_back(b); }
    }
    if (t.size() < 2) die("time series " + p + " has fewer than 2 samples");
  }
  double at(double x) const
  {
    const double eps = 1e-9 * (t.back() - t.front());
    if (x < t.front() - eps || x > t.back() + eps)
    {
      std::ostringstream m;
      m << "load time " << x << " s outside " << name << " [" << t.front()
        << ", " << t.back() << "] s";
      die(m.str());
    }
    auto it = std::lower_bound(t.begin(), t.end(), x - eps);
    size_t i = std::min<size_t>(std::max<long>(it - t.begin(), 1), t.size() - 1);
    const double w = (x - t[i - 1]) / (t[i] - t[i - 1]);
    return (1.0 - w) * v[i - 1] + w * v[i];
  }
};

// --------------------------------------------- |A| (entry-wise), any AIJ
Mat abs_copy(Mat A)
{
  Mat B;
  MatDuplicate(A, MAT_COPY_VALUES, &B);
  PetscBool is_mpi;
  PetscObjectTypeCompare((PetscObject) B, MATMPIAIJ, &is_mpi);
  std::vector<Mat> blocks;
  if (is_mpi)
  {
    Mat Ad, Ao;
    const PetscInt* cmap;
    MatMPIAIJGetSeqAIJ(B, &Ad, &Ao, &cmap);
    blocks = {Ad, Ao};
  }
  else
    blocks = {B};
  for (Mat S : blocks)
  {
    MatInfo info;
    MatGetInfo(S, MAT_LOCAL, &info);
    PetscScalar* a;
    MatSeqAIJGetArray(S, &a);
    for (PetscInt k = 0; k < (PetscInt) info.nz_used; ++k) a[k] = PetscAbsScalar(a[k]);
    MatSeqAIJRestoreArray(S, &a);
  }
  MatAssemblyBegin(B, MAT_FINAL_ASSEMBLY);
  MatAssemblyEnd(B, MAT_FINAL_ASSEMBLY);
  return B;
}

void binarize(Vec s)
{
  PetscScalar* a;
  PetscInt n;
  VecGetLocalSize(s, &n);
  VecGetArray(s, &a);
  for (PetscInt i = 0; i < n; ++i) a[i] = (PetscRealPart(a[i]) != 0.0) ? 1.0 : 0.0;
  VecRestoreArray(s, &a);
}

// ------------------------------------------------- explicit B on an index set
//  Rows/cols restricted to IS `is` (all local rows when no halo).  Mtilde_B
//  diagonal: a = dinv .* (F - K u_p - D v_p).
struct BLocal
{
  IS is = NULL;
  Mat K = NULL, D = NULL, C = NULL;   // K, D on is x is; C = C_B(:, is)
  Vec dinv = NULL;                     // 1 / diag(Mtilde_B) on is (explicit B)
  KSP ksp = NULL;                      // Mtilde_B solver (implicit B, is = all)
  Vec u, v, a, up, vp, rhs, tmp, f;    // work vectors on is
  PetscInt nglob = 0;
  double dt, beta, gamma;
  int m;

  void setup(Mat KB, Mat DB, Mat CB, Vec dinvB, IS is_, const carl::NewmarkParams& nm, int m_)
  {
    is = is_;
    dt = nm.deltat; beta = nm.beta; gamma = nm.gamma; m = m_;
    MatCreateSubMatrix(KB, is, is, MAT_INITIAL_MATRIX, &K);
    if (DB) MatCreateSubMatrix(DB, is, is, MAT_INITIAL_MATRIX, &D);
    PetscInt r0, r1;
    MatGetOwnershipRange(CB, &r0, &r1);
    IS rows;
    ISCreateStride(g_comm, r1 - r0, r0, 1, &rows);
    MatCreateSubMatrix(CB, rows, is, MAT_INITIAL_MATRIX, &C);
    ISDestroy(&rows);
    MatCreateVecs(K, &u, NULL);
    for (Vec* w : {&v, &a, &up, &vp, &rhs, &tmp, &f}) VecDuplicate(u, w);
    Vec sub;
    VecGetSubVector(dinvB, is, &sub);
    VecDuplicate(u, &dinv);
    VecCopy(sub, dinv);
    VecRestoreSubVector(dinvB, is, &sub);
    ISGetSize(is, &nglob);
  }

  // m steps from rest, load (j/m) f; leaves (u, v, a) at t_m
  void ramp_from_rest(Vec f_in)
  {
    VecZeroEntries(u); VecZeroEntries(v); VecZeroEntries(a);
    for (int j = 1; j <= m; ++j)
    {
      VecCopy(u, up);
      VecAXPY(up, dt, v);
      VecAXPY(up, (0.5 - beta) * dt * dt, a);
      VecCopy(v, vp);
      VecAXPY(vp, (1.0 - gamma) * dt, a);
      MatMult(K, up, rhs);
      VecScale(rhs, -1.0);
      if (D) { MatMult(D, vp, tmp); VecAXPY(rhs, -1.0, tmp); }
      VecAXPY(rhs, (double) j / (double) m, f_in);
      if (ksp) KSPSolve(ksp, rhs, a);
      else     VecPointwiseMult(a, dinv, rhs);
      VecWAXPY(u, beta * dt * dt, a, up);
      VecWAXPY(v, gamma * dt, a, vp);
    }
  }

  void destroy()
  {
    if (K) MatDestroy(&K); if (D) MatDestroy(&D); if (C) MatDestroy(&C);
    for (Vec* w : {&dinv, &u, &v, &a, &up, &vp, &rhs, &tmp, &f}) if (*w) VecDestroy(w);
  }
};

// ------------------------------------------------ MPMD SEM3D client (model B)
//  Protocol with sem3d_carl.exe over inter-communicator (CArl rank 0 <-> SEM3D rank 0):
//    startup: recv hdr[3]={L, n_band_nodes, m} (tag 100), dt (tag 101), dinvB_band (tag 102)
//    commands (tag 200): 0=STOP, 1=FREE, 2=APPLY, 3=CORRECT
struct Sem3DB
{
  MPI_Comm inter = MPI_COMM_NULL;
  VecScatter scat0 = NULL;
  Vec vseq = NULL;
  PetscInt L = 0;
  std::vector<double> buf;

  void setup(MPI_Comm inter_, Vec vec_L)
  {
    inter = inter_;
    VecGetSize(vec_L, &L);
    VecScatterCreateToZero(vec_L, &scat0, &vseq);
    if (g_rank == 0) buf.resize((size_t) L);
  }

  void handshake(Mat CB, Vec* dinvB_out, double dt_B, int m)
  {
    int32_t hdr[3] = {0, 0, 0};
    double dt_sem = 0.0;
    if (g_rank == 0)
    {
      MPI_Recv(hdr, 3, MPI_INT, 0, 100, inter, MPI_STATUS_IGNORE);
      MPI_Recv(&dt_sem, 1, MPI_DOUBLE, 0, 101, inter, MPI_STATUS_IGNORE);
    }
    MPI_Bcast(hdr, 3, MPI_INT, 0, g_comm);
    MPI_Bcast(&dt_sem, 1, MPI_DOUBLE, 0, g_comm);
    if ((PetscInt) hdr[0] != L)
      die("SEM3D L (" + std::to_string(hdr[0]) + ") != CArl L (" + std::to_string(L) + ")");
    if (hdr[2] != m)
      die("SEM3D m (" + std::to_string(hdr[2]) + ") != CArl m (" + std::to_string(m) + ")");
    if (std::abs(dt_sem - dt_B) > 1e-12 * dt_B)
      die("SEM3D dt (" + std::to_string(dt_sem) + ") != CArl dt_B (" + std::to_string(dt_B) + ")");
    const PetscInt ncols = 3 * (PetscInt) hdr[1];
    PetscInt cb_r, cb_c;
    MatGetSize(CB, &cb_r, &cb_c);
    if (cb_r != L || cb_c != ncols)
      die("CB_band shape (" + std::to_string(cb_r) + " x " + std::to_string(cb_c) +
          ") != (" + std::to_string(L) + " x " + std::to_string(ncols) + ")");
    std::vector<double> dinv_buf((size_t) ncols);
    if (g_rank == 0)
      MPI_Recv(dinv_buf.data(), (int) ncols, MPI_DOUBLE, 0, 102, inter, MPI_STATUS_IGNORE);
    MPI_Bcast(dinv_buf.data(), (int) ncols, MPI_DOUBLE, 0, g_comm);
    Vec dinv;
    MatCreateVecs(CB, &dinv, NULL);
    PetscInt c0, c1;
    VecGetOwnershipRange(dinv, &c0, &c1);
    PetscScalar* a;
    VecGetArray(dinv, &a);
    for (PetscInt i = c0; i < c1; ++i) a[i - c0] = dinv_buf[(size_t) i];
    VecRestoreArray(dinv, &a);
    *dinvB_out = dinv;
    if (g_rank == 0)
      std::cout << "  [MPMD] SEM3D handshake OK: L = " << L << ", band_nodes = " << hdr[1]
                << ", m = " << m << ", dt = " << dt_sem << std::endl;
  }

  void gather_to_buf(Vec x)
  {
    VecScatterBegin(scat0, x, vseq, INSERT_VALUES, SCATTER_FORWARD);
    VecScatterEnd(scat0, x, vseq, INSERT_VALUES, SCATTER_FORWARD);
    if (g_rank == 0)
    {
      const PetscScalar* a;
      VecGetArrayRead(vseq, &a);
      for (PetscInt i = 0; i < L; ++i) buf[(size_t) i] = PetscRealPart(a[i]);
      VecRestoreArrayRead(vseq, &a);
    }
  }

  void scatter_from_buf(Vec y)
  {
    if (g_rank == 0)
    {
      PetscScalar* a;
      VecGetArray(vseq, &a);
      for (PetscInt i = 0; i < L; ++i) a[i] = buf[(size_t) i];
      VecRestoreArray(vseq, &a);
    }
    VecScatterBegin(scat0, vseq, y, INSERT_VALUES, SCATTER_REVERSE);
    VecScatterEnd(scat0, vseq, y, INSERT_VALUES, SCATTER_REVERSE);
  }

  void free_start(int n)
  {
    if (g_rank == 0)
    {
      int32_t cmd = 1, step_n = (int32_t) n;
      MPI_Send(&cmd, 1, MPI_INT, 0, 200, inter);
      MPI_Send(&step_n, 1, MPI_INT, 0, 201, inter);
    }
  }

  void free_wait(Vec y_free)
  {
    if (g_rank == 0)
      MPI_Recv(buf.data(), (int) L, MPI_DOUBLE, 0, 202, inter, MPI_STATUS_IGNORE);
    scatter_from_buf(y_free);
  }

  void free_step(int n, Vec y_free)
  {
    free_start(n);
    free_wait(y_free);
  }

  void apply(Vec p, Vec y)
  {
    gather_to_buf(p);
    if (g_rank == 0)
    {
      int32_t cmd = 2;
      MPI_Send(&cmd, 1, MPI_INT, 0, 200, inter);
      MPI_Send(buf.data(), (int) L, MPI_DOUBLE, 0, 203, inter);
      MPI_Recv(buf.data(), (int) L, MPI_DOUBLE, 0, 204, inter, MPI_STATUS_IGNORE);
    }
    scatter_from_buf(y);
  }

  void correct_start(Vec lam)
  {
    gather_to_buf(lam);
    if (g_rank == 0)
    {
      int32_t cmd = 3;
      MPI_Send(&cmd, 1, MPI_INT, 0, 200, inter);
      MPI_Send(buf.data(), (int) L, MPI_DOUBLE, 0, 205, inter);
    }
  }

  void correct_wait(Vec y_corr, double stats[6])
  {
    if (g_rank == 0)
    {
      MPI_Recv(buf.data(), (int) L, MPI_DOUBLE, 0, 206, inter, MPI_STATUS_IGNORE);
      MPI_Recv(stats, 6, MPI_DOUBLE, 0, 207, inter, MPI_STATUS_IGNORE);
    }
    scatter_from_buf(y_corr);
  }

  void correct(Vec lam, Vec y_corr, double stats[6])
  {
    correct_start(lam);
    correct_wait(y_corr, stats);
  }

  void stop()
  {
    if (g_rank == 0)
    {
      int32_t cmd = 0;
      MPI_Send(&cmd, 1, MPI_INT, 0, 200, inter);
    }
  }

  void destroy()
  {
    if (scat0) VecScatterDestroy(&scat0);
    if (vseq) VecDestroy(&vseq);
  }
};

// ------------------------------------------------------------- H context
struct HCtx
{
  Mat CA;            // L x nA
  KSP kspA;          // Mtilde_A, factorised once
  Vec tA, sA;        // nA work
  double sclA;       // gamma_A dT
  BLocal* B = NULL;  // halo B (libMesh mode)
  Sem3DB* semB = NULL; // MPMD SEM3D (sem3d mode)
  Mat HB = NULL;     // optional precomputed H_B (MATMPIDENSE or MATMPIAIJ)
  BLocal* Aex = NULL; // explicit A (-ph_A explicit): halo ramp of mA sub-steps
  Sem3DB* extA = NULL; // external MPMD A (-ph_A ext, e.g. SPECFEM3D)
  Mat HF = NULL;     // optional precomputed H_A of the explicit/ext A (-ph_hf_file)
  Vec yB;            // L work
  long n_apply = 0;
};

PetscErrorCode H_mult(Mat H, Vec p, Vec y)
{
  HCtx* c;
  MatShellGetContext(H, &c);
  if (c->HF)                      // explicit/ext A, precomputed H_A
    MatMult(c->HF, p, y);
  else if (c->extA)               // external MPMD A: live APPLY
    c->extA->apply(p, y);
  else if (c->Aex)                // explicit A: C_A R_A C_A^T p, mA-step halo ramp
  {
    MatMultTranspose(c->Aex->C, p, c->Aex->f);
    c->Aex->ramp_from_rest(c->Aex->f);
    MatMult(c->Aex->C, c->Aex->v, y);
  }
  else                            // implicit A: C_A (gA dT Mtilde_A^-1) C_A^T p
  {
    MatMultTranspose(c->CA, p, c->tA);
    KSPSolve(c->kspA, c->tA, c->sA);
    MatMult(c->CA, c->sA, y);
    VecScale(y, c->sclA);
  }
  // B: precomputed H_B (dense or sparse AIJ) OR live halo APPLY
  if (c->HB)
    MatMult(c->HB, p, c->yB);
  else if (c->semB)
    c->semB->apply(p, c->yB);
  else
  {
    MatMultTranspose(c->B->C, p, c->B->f);
    c->B->ramp_from_rest(c->B->f);
    MatMult(c->B->C, c->B->v, c->yB);
  }
  VecAXPY(y, 1.0, c->yB);
  c->n_apply++;
  return 0;
}

// Load precomputed H_B: accepts either self-describing HB_MAGIC binary (distributed
// row-wise into MATMPIDENSE, strict header check) OR standard PETSc .petscmat
// (MATMPIAIJ sparse or MATMPIDENSE via MatLoad).
Mat load_hb_matrix(const std::string& path, Vec proto_L, PetscInt L_exp, int m_exp, double dt_exp)
{
  constexpr int32_t HB_MAGIC = 20260502;
  std::FILE* f = std::fopen(path.c_str(), "rb");
  if (!f) die("cannot open -ph_hb_file: " + path);
  int32_t magic = 0;
  if (std::fread(&magic, sizeof(int32_t), 1, f) != 1) die("truncated -ph_hb_file: " + path);

  if (magic == HB_MAGIC)
  {
    int32_t hdr_i[7] = {0};
    double hdr_d[2] = {0.0, 0.0};
    if (std::fread(hdr_i, sizeof(int32_t), 7, f) != 7 || std::fread(hdr_d, sizeof(double), 2, f) != 2)
      die("truncated HB_MAGIC header: " + path);
    const int32_t L_f = hdr_i[0], m_f = hdr_i[1], ngll_f = hdr_i[2], nprocs_f = hdr_i[3];
    const int32_t nband_f = hdr_i[4], c0_f = hdr_i[5], c1_f = hdr_i[6];
    const double dt_f = hdr_d[0], cb_chk = hdr_d[1];
    if ((PetscInt) L_f != L_exp) die("hb_file L (" + std::to_string(L_f) + ") != " + std::to_string(L_exp));
    if (m_f != m_exp) die("hb_file m (" + std::to_string(m_f) + ") != " + std::to_string(m_exp));
    if (c0_f != 1 || c1_f != L_f) die("hb_file is a partial chunk (" + std::to_string(c0_f) + ".." + std::to_string(c1_f) + "), merge first");
    if (std::abs(dt_f - dt_exp) > 1e-12 * dt_exp) die("hb_file dt mismatch");

    PetscInt r0, r1, m_loc;
    VecGetOwnershipRange(proto_L, &r0, &r1);
    m_loc = r1 - r0;
    Mat HB;
    MatCreateDense(g_comm, m_loc, m_loc, L_exp, L_exp, NULL, &HB);
    PetscScalar* arr;
    MatDenseGetArrayWrite(HB, &arr);
    const long long byte_off = 48LL + (long long) r0 * (long long) L_exp * (long long) sizeof(double);
    if (::fseeko(f, (off_t) byte_off, SEEK_SET) != 0) die("fseeko failed on " + path);
    std::vector<double> row((size_t) L_exp);
    for (PetscInt i = 0; i < m_loc; ++i)
    {
      if (std::fread(row.data(), sizeof(double), (size_t) L_exp, f) != (size_t) L_exp)
        die("truncated HB data in " + path);
      for (PetscInt j = 0; j < L_exp; ++j) arr[j * m_loc + i] = row[(size_t) j];
    }
    MatDenseRestoreArrayWrite(HB, &arr);
    MatAssemblyBegin(HB, MAT_FINAL_ASSEMBLY);
    MatAssemblyEnd(HB, MAT_FINAL_ASSEMBLY);
    std::fclose(f);
    if (g_rank == 0)
      std::cout << "  [H_B] loaded HB_MAGIC dense " << L_f << " x " << L_f
                << " (m=" << m_f << ", ngll=" << ngll_f << ", dt=" << dt_f
                << ", sem_ranks=" << nprocs_f << ", nband=" << nband_f
                << ", cb_chk=" << cb_chk << ") from " << path << std::endl;
    return HB;
  }
  std::fclose(f);

  // Generic PETSc binary matrix (.petscmat: MATMPIAIJ sparse OR MATMPIDENSE)
  PetscViewer viewer;
  PetscViewerBinaryOpen(g_comm, path.c_str(), FILE_MODE_READ, &viewer);
  Mat HB;
  MatCreate(g_comm, &HB);
  MatLoad(HB, viewer);
  PetscViewerDestroy(&viewer);
  PetscInt rm, rn;
  MatGetSize(HB, &rm, &rn);
  if (rm != L_exp || rn != L_exp)
    die("petscmat H_B shape (" + std::to_string(rm) + " x " + std::to_string(rn) + ") != L x L");
  MatType mtype;
  MatGetType(HB, &mtype);
  if (g_rank == 0)
    std::cout << "  [H_B] loaded PETSc " << mtype << " " << rm << " x " << rn << " from " << path << std::endl;
  return HB;
}

// Compute exact dense H_A^(0) = sclA * C_A * Mtilde_A^{-1} * C_A^T via blocked KSPMatSolve
Mat compute_exact_HA0_dense(Mat CA, KSP kspA, double sclA, Vec proto_L)
{
  PetscInt L, nA, r0, r1, m_loc, nA_loc;
  MatGetSize(CA, &L, &nA);
  VecGetOwnershipRange(proto_L, &r0, &r1);
  m_loc = r1 - r0;
  MatGetLocalSize(CA, NULL, &nA_loc);

  Mat CAT;
  MatTranspose(CA, MAT_INITIAL_MATRIX, &CAT); // nA x L

  Mat HA0;
  MatCreateDense(g_comm, m_loc, m_loc, L, L, NULL, &HA0);
  PetscScalar* ha_arr;
  PetscInt lda_h = 0;
  MatDenseGetArrayWrite(HA0, &ha_arr);
  MatDenseGetLDA(HA0, &lda_h);

  PetscInt a0, a1;
  MatGetOwnershipRange(CAT, &a0, &a1);
  IS rows_is;
  ISCreateStride(g_comm, a1 - a0, a0, 1, &rows_is);
  PetscMPIInt comm_size = 1;
  MPI_Comm_size(g_comm, &comm_size);

  const PetscInt blk = 128;
  PetscLogDouble t0, t1;
  PetscTime(&t0);
  for (PetscInt j0 = 0; j0 < L; j0 += blk)
  {
    const PetscInt nb = std::min(blk, L - j0);
    // Partition [j0, j0+nb) across ranks so global IS length is nb (NOT comm_size * nb!)
    const PetscInt base = nb / comm_size, rem = nb % comm_size;
    const PetscInt loc_n = base + (g_rank < rem ? 1 : 0);
    const PetscInt loc_first = j0 + g_rank * base + std::min<PetscInt>(g_rank, rem);
    IS cols_is;
    ISCreateStride(g_comm, loc_n, loc_first, 1, &cols_is);

    Mat CAT_sub, B_den, X_den, Y_den;
    MatCreateSubMatrix(CAT, rows_is, cols_is, MAT_INITIAL_MATRIX, &CAT_sub);
    MatConvert(CAT_sub, MATMPIDENSE, MAT_INITIAL_MATRIX, &B_den);
    MatDuplicate(B_den, MAT_DO_NOT_COPY_VALUES, &X_den);
    KSPMatSolve(kspA, B_den, X_den);
    MatMatMult(CA, X_den, MAT_INITIAL_MATRIX, PETSC_DETERMINE, &Y_den);
    MatScale(Y_den, sclA);

    PetscInt ym = 0, yn = 0, y_mloc = 0, lda_y = 0;
    MatGetSize(Y_den, &ym, &yn);
    MatGetLocalSize(Y_den, &y_mloc, NULL);
    if (yn != nb || y_mloc != m_loc)
      die("compute_exact_HA0_dense: Y_den layout mismatch");
    const PetscScalar* y_arr;
    MatDenseGetArrayRead(Y_den, &y_arr);
    MatDenseGetLDA(Y_den, &lda_y);
    for (PetscInt c = 0; c < nb; ++c)
      for (PetscInt i = 0; i < m_loc; ++i)
        ha_arr[(j0 + c) * lda_h + i] = y_arr[c * lda_y + i];
    MatDenseRestoreArrayRead(Y_den, &y_arr);

    MatDestroy(&Y_den); MatDestroy(&X_den); MatDestroy(&B_den);
    MatDestroy(&CAT_sub); ISDestroy(&cols_is);
    if (g_rank == 0 && (((j0 / blk + 1) % 10 == 0) || j0 + nb == L))
    {
      PetscTime(&t1);
      std::cout << "  [P0] H_A^(0) progress: " << (j0 + nb) << "/" << L
                << " cols (" << (t1 - t0) << " s)" << std::endl;
    }
  }
  ISDestroy(&rows_is);
  MatDenseRestoreArrayWrite(HA0, &ha_arr);
  MatAssemblyBegin(HA0, MAT_FINAL_ASSEMBLY);
  MatAssemblyEnd(HA0, MAT_FINAL_ASSEMBLY);
  MatDestroy(&CAT);
  PetscTime(&t1);
  if (g_rank == 0)
    std::cout << "  [P0] assembled exact H_A^(0) (" << L << " x " << L << ") via blocked KSPMatSolve in "
              << (t1 - t0) << " s" << std::endl;
  return HA0;
}

// ------------------------------------------------------- preconditioner
struct PCtx
{
  int mode = 0;      // 0 none, 1 jacobi, 2 sparse/dense KSP
  Mat P = NULL;
  KSP kspP = NULL;
  Vec dinv = NULL;
  Vec sx = NULL, sy = NULL;
  VecScatter sc_to_p = NULL, sc_from_p = NULL;
};

PetscErrorCode P_apply(PC pc, Vec x, Vec y)
{
  PCtx* c;
  PCShellGetContext(pc, &c);
  if (c->mode == 2)
  {
    if (c->sc_to_p)
    {
      VecScatterBegin(c->sc_to_p, x, c->sx, INSERT_VALUES, SCATTER_FORWARD);
      VecScatterEnd(c->sc_to_p, x, c->sx, INSERT_VALUES, SCATTER_FORWARD);
      KSPSolve(c->kspP, c->sx, c->sy);
      VecScatterBegin(c->sc_from_p, c->sy, y, INSERT_VALUES, SCATTER_FORWARD);
      VecScatterEnd(c->sc_from_p, c->sy, y, INSERT_VALUES, SCATTER_FORWARD);
    }
    else
      KSPSolve(c->kspP, x, y);
  }
  else if (c->mode == 1) VecPointwiseMult(y, c->dinv, x);
  else VecCopy(x, y);
  return 0;
}

// C diag(dinv) C^T  (dinv on C's columns)
Mat cdct(Mat C, Vec dinv)
{
  Mat Cs, R;
  MatDuplicate(C, MAT_COPY_VALUES, &Cs);
  MatDiagonalScale(Cs, NULL, dinv);
  MatMatTransposeMult(Cs, C, MAT_INITIAL_MATRIX, PETSC_DETERMINE, &R);
  MatDestroy(&Cs);
  return R;
}

void write_vec(Vec v, const std::string& p) { carl::write_PETSC_vector(v, p, 0, g_comm, 1); }

double rel(Vec x, Vec ref)
{
  Vec d;
  VecDuplicate(x, &d);
  VecWAXPY(d, -1.0, ref, x);
  PetscReal a, b;
  VecNorm(d, NORM_2, &a);
  VecNorm(ref, NORM_2, &b);
  VecDestroy(&d);
  return b > 0 ? a / b : a;
}
} // namespace

#include "ph_explicit_model.h"   // explicit A, SparseSeries, dense ramp H, HB_MAGIC writer

// =========================================================================
int run_ph(int argc, char** argv, MPI_Comm carl_comm, bool use_sem3d, MPI_Comm inter_comm,
           bool use_extA = false, MPI_Comm inter_comm_A = MPI_COMM_NULL)
{
  libMesh::LibMeshInit init(argc, argv, carl_comm);
  libMesh::Parallel::Communicator& WorldComm = init.comm();
  g_comm = WorldComm.get();
  g_rank = WorldComm.rank();

  GetPot command_line(argc, argv);
  GetPot field_parser;
  std::string deck, outdir = "work_mf";
  if (!command_line.search(2, "--inputfile", "-i")) die("usage: -i <dyn deck> -o <out dir>");
  deck = command_line.next(deck);
  field_parser.parse_input_file(deck, "#", "\n", " \t\n");
  if (command_line.search(2, "--output", "-o")) outdir = command_line.next(outdir);

  carl::feti_loop_dyn_params ip;
  get_input_params(field_parser, ip);
  const carl::NewmarkParams nmA = ip.newmark_A, nmB = ip.newmark_B;
  // m = dT / dt_B, ROUNDED (the deck parser truncates: 2.97e-3 / 1.485e-3 can give 1)
  const int m = std::max(1, (int) std::lround(nmA.deltat / nmB.deltat));
  if (std::abs(m * nmB.deltat - nmA.deltat) > 1e-9 * nmA.deltat)
    die("dT_A = " + std::to_string(nmA.deltat) + " is not an integer multiple of dt_B = " + std::to_string(nmB.deltat));
  if (m != ip.inner_loop_times && g_rank == 0)
    std::cout << "[PH-mf] WARNING: deck parser m = " << ip.inner_loop_times << " (truncated), using m = " << m << std::endl;
  if (nmA.alpha != 0.0 || nmB.alpha != 0.0) die("HHT alpha != 0 is not supported");
  const bool sparse_src = ip.force_prepare_method == carl::ForcePrepareMethod::SPARSE_SERIES;
  if (ip.force_prepare_method != carl::ForcePrepareMethod::MODAL_PRODUCT && !sparse_src)
    die("ForcePrepareMethod must be ModalProduct (modal x time series) or SparseSeries");

  // A: implicit (one Newmark step of dT per coarse step) or explicit with its
  // own sub-cycle of mA steps of dT / mA (NewmarkParametersA keeps deltat = dT,
  // the coarse step, so that m and the step count stay those of the deck)
  char a_mode[32] = "implicit";
  PetscInt mA = 1;
  PetscOptionsGetString(NULL, NULL, "-ph_A", a_mode, sizeof(a_mode), NULL);
  PetscOptionsGetInt(NULL, NULL, "-ph_mA", &mA, NULL);
  const bool A_explicit = std::string(a_mode) == "explicit";
  const bool A_ext      = std::string(a_mode) == "ext";
  if (!A_explicit && !A_ext && std::string(a_mode) != "implicit") die("-ph_A must be implicit, explicit or ext");
  if (A_ext != use_extA) die("-ph_A ext MPMD intercomm mismatch");
  if ((A_explicit || A_ext) && (mA < 1 || nmA.beta != 0.0))
    die("-ph_A explicit/ext needs -ph_mA >= 1 and beta_A = 0 (NewmarkParametersA: deltat = coarse dT)");
  carl::NewmarkParams nmAs = nmA;      // A's sub-step (explicit/ext A)
  if (A_explicit || A_ext) nmAs.deltat = nmA.deltat / (double) mA;

  carl::dyn_force_params fp;
  std::string src_mat, src_bin;
  double src_dt = 0.0;
  if (!(A_ext && use_sem3d))
  {
    GetPot fparser;
    fparser.parse_input_file(ip.force_prepare_params, "#", "\n", " \t\n");
    if (sparse_src && !A_ext)
    {
      if (!fparser.search(1, "SourceMatrixA") ) die("SparseSeries: missing SourceMatrixA");
      src_mat = fparser.next(src_mat);
      if (!fparser.search(1, "SourceSeriesA")) die("SparseSeries: missing SourceSeriesA");
      src_bin = fparser.next(src_bin);
      if (!fparser.search(1, "SourceDtA")) die("SparseSeries: missing SourceDtA");
      src_dt = fparser.next(src_dt);
      if (!use_sem3d) die("SparseSeries is wired for -ph_B sem3d (B carries no external load)");
    }
    else
      carl::get_input_params(fparser, ip.force_prepare_method, fp);
  }

  // ------------------------------------------------------------ options
  PetscInt nsteps = ip.outer_loop_times, recycle_max = 40;
  PetscReal rtol = 1e-11, recycle_tol = 1e-10;
  PetscBool use_halo = PETSC_TRUE, check_halo = PETSC_TRUE;
  char pcmode[32] = "sparse", pcA[32] = "diag", dense_path[PETSC_MAX_PATH_LEN] = "";
  char cb_band_path[PETSC_MAX_PATH_LEN] = "", ca_band_path[PETSC_MAX_PATH_LEN] = "", hb_path[PETSC_MAX_PATH_LEN] = "";
  PetscBool has_dense = PETSC_FALSE, has_cb_band = PETSC_FALSE, has_ca_band = PETSC_FALSE, has_hb = PETSC_FALSE;
  PetscOptionsGetInt(NULL, NULL, "-ph_steps", &nsteps, NULL);
  PetscOptionsGetInt(NULL, NULL, "-ph_recycle", &recycle_max, NULL);
  PetscOptionsGetReal(NULL, NULL, "-ph_rtol", &rtol, NULL);
  PetscOptionsGetReal(NULL, NULL, "-ph_recycle_tol", &recycle_tol, NULL);
  PetscOptionsGetBool(NULL, NULL, "-ph_halo", &use_halo, NULL);
  PetscOptionsGetBool(NULL, NULL, "-ph_check_halo", &check_halo, NULL);
  PetscOptionsGetString(NULL, NULL, "-ph_pc", pcmode, sizeof(pcmode), NULL);
  PetscOptionsGetString(NULL, NULL, "-ph_pc_A", pcA, sizeof(pcA), NULL);
  PetscOptionsGetString(NULL, NULL, "-ph_check_dense", dense_path, sizeof(dense_path), &has_dense);
  PetscOptionsGetString(NULL, NULL, "-ph_cb_band", cb_band_path, sizeof(cb_band_path), &has_cb_band);
  PetscOptionsGetString(NULL, NULL, "-ph_ca_band", ca_band_path, sizeof(ca_band_path), &has_ca_band);
  PetscOptionsGetString(NULL, NULL, "-ph_hb_file", hb_path, sizeof(hb_path), &has_hb);
  char hf_path[PETSC_MAX_PATH_LEN] = "", hf_dump[PETSC_MAX_PATH_LEN] = "";
  PetscBool has_hf = PETSC_FALSE, has_hf_dump = PETSC_FALSE;
  PetscInt hf_blk = 128, g5_every = 0;
  PetscOptionsGetString(NULL, NULL, "-ph_hf_file", hf_path, sizeof(hf_path), &has_hf);
  PetscOptionsGetString(NULL, NULL, "-ph_dump_hf", hf_dump, sizeof(hf_dump), &has_hf_dump);
  PetscOptionsGetInt(NULL, NULL, "-ph_hf_blk", &hf_blk, NULL);
  PetscOptionsGetInt(NULL, NULL, "-ph_g5_every", &g5_every, NULL);
  PetscInt out_every = 1;                // write {disp,speed}_{A,B} every N coarse steps (0: never)
  PetscOptionsGetInt(NULL, NULL, "-ph_out_every", &out_every, NULL);
  if (has_hf && !(A_explicit || A_ext))
    die("-ph_hf_file needs -ph_A explicit or ext");
  if ((has_hf_dump || g5_every > 0) && !A_explicit)
    die("-ph_dump_hf / -ph_g5_every need -ph_A explicit");
  if (has_hf_dump && (has_hf || std::string(pcmode) != "exact_p0"))
    die("-ph_dump_hf writes the H_A that -ph_pc exact_p0 computes (and is pointless with -ph_hf_file)");

  if (g_rank == 0)
  {
    std::cout << "\n[PH-mf] Time-PH, matrix-free interface CG, "
              << (A_ext ? "MPMD ext-A + " : "")
              << (use_sem3d ? "MPMD SEM3D (model B)" : "in-process B") << "\n"
              << "  A: " << (A_ext ? "EXTERNAL MPMD, mA = " + std::to_string((long) mA) + ", dt_A = " + std::to_string(nmAs.deltat)
                           : A_explicit ? "EXPLICIT, mA = " + std::to_string((long) mA) + ", dt_A = " + std::to_string(nmAs.deltat)
                                        : std::string("implicit"))
              << (A_ext ? ", source internal to ext-A" : (sparse_src ? ", source SparseSeries" : ", source ModalProduct")) << "\n"
              << "  m = " << m << ", dT_A = " << nmA.deltat << " (beta " << nmA.beta
              << ", gamma " << nmA.gamma << "), dt_B = " << nmB.deltat << " (beta "
              << nmB.beta << ", gamma " << nmB.gamma << "), steps = " << nsteps << "\n"
              << "  pc = " << pcmode << " (A term: " << pcA << "), rtol = " << rtol
              << ", recycle k_max = " << recycle_max << ", halo = " << (use_halo ? "on" : "off")
              << "\n  out = " << outdir << std::endl;
    if (!mkdir_p(outdir + "/results")) die("cannot create " + outdir + "/results");
  }
  MPI_Barrier(g_comm);

  PetscLogDouble t_start, t_now;
  PetscTime(&t_start);

  // ------------------------------------------------------------ matrices
  Mat MtA = NULL, KA = NULL, DA = NULL;
  Mat CA = load_mat(has_ca_band ? std::string(ca_band_path) : ip.matrix_A.coupling);
  Mat CB = load_mat(has_cb_band ? std::string(cb_band_path) : ip.matrix_B.coupling);
  Mat MtB = NULL, KB = NULL, DB = NULL;
  auto nonzero = [](Mat M) { PetscReal n; MatNorm(M, NORM_FROBENIUS, &n); return n > 0; };
  if (!A_ext)
  {
    MtA = load_mat(ip.matrix_A.mass_tilde);
    KA  = load_mat(ip.matrix_A.stiffness);
    if (!ip.matrix_A.damping.empty() && exists(ip.matrix_A.damping))
    { DA = load_mat(ip.matrix_A.damping); if (!nonzero(DA)) MatDestroy(&DA); }
  }
  if (!use_sem3d)
  {
    MtB = load_mat(ip.matrix_B.mass_tilde);
    KB = load_mat(ip.matrix_B.stiffness);
    if (!ip.matrix_B.damping.empty() && exists(ip.matrix_B.damping))
    { DB = load_mat(ip.matrix_B.damping); if (!nonzero(DB)) MatDestroy(&DB); }
  }

  PetscInt L, nA, nB;
  MatGetSize(CA, &L, &nA);
  MatGetSize(CB, NULL, &nB);

  Vec modalA = NULL, modalB = NULL;
  Series serA, serB;
  SparseSeries srcA;
  if (!A_ext)
  {
    if (sparse_src)
      srcA.load(src_mat, src_bin, src_dt, MtA);
    else
    {
      modalA = load_vec(fp.modal_A);
      serA.read(fp.time_series_A);
    }
  }
  if (!use_sem3d)
  {
    modalB = load_vec(fp.modal_B);
    serB.read(fp.time_series_B);
  }
  // r += f_A^ext(t)
  auto add_src = [&](double t, Vec r) {
    if (sparse_src) { srcA.eval(t, srcA.f); VecAXPY(r, 1.0, srcA.f); }
    else            VecAXPY(r, serA.at(t), modalA);
  };

  // ------------------------------------------- A: factorise Mtilde_A once (implicit A)
  KSP kspA = NULL;
  if (!A_explicit && !A_ext)
  {
  KSPCreate(g_comm, &kspA);
  KSPSetOptionsPrefix(kspA, "a_");
  KSPSetOperators(kspA, MtA, MtA);
  {
    KSPSetType(kspA, KSPPREONLY);
    PC pc;
    KSPGetPC(kspA, &pc);
    PCSetType(pc, PCCHOLESKY);
    PCFactorSetMatSolverType(pc, MATSOLVERMUMPS);
  }
  KSPSetFromOptions(kspA);
  KSPSetUp(kspA);
  }

  // ------------------------------------------- B: libMesh or MPMD SEM3D
  Vec dB = NULL, dinvB = NULL;
  bool B_implicit = false;
  KSP kspB = NULL;
  IS is_all = NULL, is_halo = NULL;
  BLocal Bh;
  Sem3DB semB;
  HCtx hc;
  hc.CA = CA; hc.kspA = kspA; hc.sclA = nmA.gamma * nmA.deltat;
  MatCreateVecs(CA, &hc.tA, &hc.yB);
  VecDuplicate(hc.tA, &hc.sA);

  if (use_sem3d)
  {
    semB.setup(inter_comm, hc.yB);
    semB.handshake(CB, &dinvB, nmB.deltat, m);
    hc.semB = &semB;
    check_halo = PETSC_FALSE;
  }
  else
  {
    MatCreateVecs(MtB, &dB, NULL);
    MatGetDiagonal(MtB, dB);
    {
      Vec x, y, z;
      VecDuplicate(dB, &x); VecDuplicate(dB, &y); VecDuplicate(dB, &z);
      PetscRandom rnd;
      PetscRandomCreate(g_comm, &rnd);
      PetscRandomSetFromOptions(rnd);
      VecSetRandom(x, rnd);
      PetscRandomDestroy(&rnd);
      MatMult(MtB, x, y);
      VecPointwiseMult(z, dB, x);
      const double off = rel(z, y);
      if (g_rank == 0) std::cout << "  check Mtilde_B diagonal: ||Mx - diag(M) x|| / ||Mx|| = " << off << std::endl;
      B_implicit = off > 1e-13;
      if (B_implicit && g_rank == 0)
        std::cout << "  Mtilde_B is NOT diagonal -> implicit B: Mtilde_B factorised once "
                     "(prefix b_), no halo (an implicit step has a global domain of dependence)"
                  << std::endl;
      if (B_implicit && nmB.beta == 0.0)
        die("Mtilde_B is not diagonal but beta_B = 0: an explicit B needs a lumped mass (LumpedMass)");
      VecDestroy(&x); VecDestroy(&y); VecDestroy(&z);
    }
    VecDuplicate(dB, &dinvB);
    VecCopy(dB, dinvB);
    VecReciprocal(dinvB);
    if (B_implicit)
    {
      KSPCreate(g_comm, &kspB);
      KSPSetOptionsPrefix(kspB, "b_");
      KSPSetOperators(kspB, MtB, MtB);
      KSPSetType(kspB, KSPPREONLY);
      PC pc;
      KSPGetPC(kspB, &pc);
      PCSetType(pc, PCCHOLESKY);
      PCFactorSetMatSolverType(pc, MATSOLVERMUMPS);
      KSPSetFromOptions(kspB);
      KSPSetUp(kspB);
      use_halo = PETSC_FALSE;
    }

    // -------------------------------------- m-hop halo of the band in B
    PetscInt r0, r1;
    MatGetOwnershipRange(KB, &r0, &r1);
    ISCreateStride(g_comm, r1 - r0, r0, 1, &is_all);
    if (use_halo)
    {
      Mat aC = abs_copy(CB), aK = abs_copy(KB), aD = DB ? abs_copy(DB) : NULL;
      Vec ones, s, t;
      MatCreateVecs(CB, &s, &ones);   // s: nB (columns), ones: L
      VecSet(ones, 1.0);
      MatMultTranspose(aC, ones, s);
      binarize(s);
      VecDuplicate(s, &t);
      PetscReal n0;
      VecSum(s, &n0);
      for (int k = 0; k < m; ++k)
      {
        MatMult(aK, s, t);
        if (aD) MatMultAdd(aD, s, t, t);
        VecAXPY(s, 1.0, t);
        binarize(s);
      }
      PetscReal nh;
      VecSum(s, &nh);
      const PetscScalar* a;
      PetscInt nl, lo;
      VecGetLocalSize(s, &nl);
      VecGetOwnershipRange(s, &lo, NULL);
      VecGetArrayRead(s, &a);
      std::vector<PetscInt> idx;
      for (PetscInt i = 0; i < nl; ++i) if (PetscRealPart(a[i]) > 0) idx.push_back(lo + i);
      VecRestoreArrayRead(s, &a);
      ISCreateGeneral(g_comm, (PetscInt) idx.size(), idx.data(), PETSC_COPY_VALUES, &is_halo);
      if (g_rank == 0)
        std::cout << "  B halo: " << (long) n0 << " band dofs -> " << (long) nh << " dofs after "
                  << m << " hops of |K_B|" << (aD ? "+|D_B|" : "") << "  (" << nB
                  << " in B, " << 100.0 * nh / nB << " %)" << std::endl;
      MatDestroy(&aC); MatDestroy(&aK); if (aD) MatDestroy(&aD);
      VecDestroy(&ones); VecDestroy(&s); VecDestroy(&t);
    }
    else
      ISDuplicate(is_all, &is_halo);

    Bh.setup(KB, DB, CB, dinvB, is_halo, nmB, m);
    Bh.ksp = kspB;                       // NULL for an explicit B
    hc.B = &Bh;
  }

  // ------------------------------------------- explicit or external MPMD A
  BLocal Ah;
  Sem3DB extA;
  IS isA_all = NULL, isA_halo = NULL;
  Vec dA = NULL, dinvA = NULL;
  if (A_ext)
  {
    extA.setup(inter_comm_A, hc.yB);
    extA.handshake(CA, &dinvA, nmAs.deltat, (int) mA);
    hc.extA = &extA;
    if (has_hf)
    {
      hc.HF = load_hb_matrix(std::string(hf_path), hc.yB, L, (int) mA, nmAs.deltat);
      Vec p, y1, y2;
      VecDuplicate(hc.yB, &p); VecDuplicate(p, &y1); VecDuplicate(p, &y2);
      PetscRandom rnd;
      PetscRandomCreate(g_comm, &rnd);
      PetscRandomSetSeed(rnd, 20261208);
      PetscRandomSeed(rnd);
      for (int iv = 0; iv < 2; ++iv)
      {
        VecSetRandom(p, rnd);
        MatMult(hc.HF, p, y1);
        extA.apply(p, y2);
        const double err = rel(y1, y2);
        if (g_rank == 0)
          std::cout << "  check precomputed H_F (ext-A) vec " << (iv + 1)
                    << ": ||H_F_pre p - H_F_live p|| / ||H_F_live p|| = " << err << std::endl;
        if (err > 1e-11) die("precomputed H_F failed live-APPLY exactness check on ext-A!");
      }
      PetscRandomDestroy(&rnd);
      VecDestroy(&p); VecDestroy(&y1); VecDestroy(&y2);
    }
  }
  else if (A_explicit)
  {
    MatCreateVecs(MtA, &dA, NULL);
    MatGetDiagonal(MtA, dA);
    {
      Vec x, y, z;
      VecDuplicate(dA, &x); VecDuplicate(dA, &y); VecDuplicate(dA, &z);
      PetscRandom rnd;
      PetscRandomCreate(g_comm, &rnd);
      PetscRandomSetFromOptions(rnd);
      VecSetRandom(x, rnd);
      PetscRandomDestroy(&rnd);
      MatMult(MtA, x, y);
      VecPointwiseMult(z, dA, x);
      const double off = rel(z, y);
      if (g_rank == 0) std::cout << "  check Mtilde_A diagonal: ||Mx - diag(M) x|| / ||Mx|| = " << off << std::endl;
      if (off > 1e-13) die("-ph_A explicit needs a diagonal (GaussLobatto / lumped) mass for A");
      VecDestroy(&x); VecDestroy(&y); VecDestroy(&z);
    }
    VecDuplicate(dA, &dinvA);
    VecCopy(dA, dinvA);
    VecReciprocal(dinvA);
    PetscInt a0, a1;
    MatGetOwnershipRange(KA, &a0, &a1);
    ISCreateStride(g_comm, a1 - a0, a0, 1, &isA_all);
    isA_halo = use_halo ? ramp_halo(CA, KA, DA, (int) mA, "A") : NULL;
    if (!isA_halo) ISDuplicate(isA_all, &isA_halo);
    Ah.setup(KA, DA, CA, dinvA, isA_halo, nmAs, (int) mA);
    hc.Aex = &Ah;
    if (sparse_src)
    {
      const long nin = srcA.rows_in(isA_halo);
      if (g_rank == 0)
        std::cout << "  check envelope: source rows inside A's " << mA << "-hop halo = " << nin
                  << (nin == 0 ? "  (OK: band correction never touches the source)" :
                                 "  WARNING: envelope rule violated, W_src is approximate") << std::endl;
    }
    if (has_hf)
    {
      hc.HF = load_hb_matrix(std::string(hf_path), hc.yB, L, (int) mA, nmAs.deltat);
      Vec p, y1, y2;
      VecDuplicate(hc.yB, &p); VecDuplicate(p, &y1); VecDuplicate(p, &y2);
      PetscRandom rnd;
      PetscRandomCreate(g_comm, &rnd);
      PetscRandomSetSeed(rnd, 20261208);
      PetscRandomSeed(rnd);
      for (int iv = 0; iv < 2; ++iv)
      {
        VecSetRandom(p, rnd);
        MatMult(hc.HF, p, y1);
        MatMultTranspose(Ah.C, p, Ah.f); Ah.ramp_from_rest(Ah.f); MatMult(Ah.C, Ah.v, y2);
        const double err = rel(y1, y2);
        if (g_rank == 0)
          std::cout << "  check precomputed H_A vec " << (iv + 1) << ": ||H_A_pre p - H_A_live p|| / ||H_A_live p|| = "
                    << err << std::endl;
        if (err > 1e-11) die("precomputed H_A failed the live-APPLY exactness check");
      }
      PetscRandomDestroy(&rnd);
      VecDestroy(&p); VecDestroy(&y1); VecDestroy(&y2);
    }
  }

  // ------------------------------------------- optional precomputed H_B
  if (has_hb)
  {
    hc.HB = load_hb_matrix(std::string(hb_path), hc.yB, L, m, nmB.deltat);
    // Live-APPLY exactness verification on 2 random vectors (never trust blindly!)
    Vec pchk, y_pre, y_live;
    VecDuplicate(hc.yB, &pchk); VecDuplicate(pchk, &y_pre); VecDuplicate(pchk, &y_live);
    PetscRandom rnd;
    PetscRandomCreate(g_comm, &rnd);
    PetscRandomSetSeed(rnd, 20261207);
    PetscRandomSeed(rnd);
    for (int iv = 0; iv < 2; ++iv)
    {
      VecSetRandom(pchk, rnd);
      MatMult(hc.HB, pchk, y_pre);
      if (hc.semB)
        hc.semB->apply(pchk, y_live);
      else
      {
        MatMultTranspose(hc.B->C, pchk, hc.B->f);
        hc.B->ramp_from_rest(hc.B->f);
        MatMult(hc.B->C, hc.B->v, y_live);
      }
      const double err = rel(y_pre, y_live);
      if (g_rank == 0)
        std::cout << "  check precomputed H_B vec " << (iv + 1)
                  << ": ||H_B_pre p - H_B_live p|| / ||H_B_live p|| = " << err << std::endl;
      if (err > 1e-11) die("precomputed H_B failed live-APPLY exactness check!");
    }
    PetscRandomDestroy(&rnd);
    VecDestroy(&pchk); VecDestroy(&y_pre); VecDestroy(&y_live);
  }

  // ------------------------------------------------------- H shell
  Mat H;
  {
    PetscInt lm;
    VecGetLocalSize(hc.yB, &lm);
    MatCreateShell(g_comm, lm, lm, L, L, &hc, &H);
    MatShellSetOperation(H, MATOP_MULT, (void (*)(void)) H_mult);
  }

  // ------------------------------------------------- start-up checks
  {
    Vec p, q, Hp, Hq;
    VecDuplicate(hc.yB, &p); VecDuplicate(p, &q); VecDuplicate(p, &Hp); VecDuplicate(p, &Hq);
    PetscRandom rnd;
    PetscRandomCreate(g_comm, &rnd);
    PetscRandomSetFromOptions(rnd);
    VecSetRandom(p, rnd);
    VecSetRandom(q, rnd);
    PetscRandomDestroy(&rnd);
    MatMult(H, p, Hp);
    MatMult(H, q, Hq);
    PetscScalar pHq, qHp;
    VecDot(p, Hq, &pHq);
    VecDot(q, Hp, &qHp);
    PetscReal nHp;
    VecNorm(Hp, NORM_2, &nHp);
    if (g_rank == 0)
      std::cout << "  check symmetry: |p'Hq - q'Hp| / |p'Hq| = "
                << std::abs(PetscRealPart(pHq - qHp)) / std::abs(PetscRealPart(pHq)) << std::endl;

    if (check_halo && use_halo)
    {
      BLocal Bf;
      Bf.setup(KB, DB, CB, dinvB, is_all, nmB, m);
      Vec yh, yf;
      VecDuplicate(p, &yh); VecDuplicate(p, &yf);
      MatMultTranspose(Bh.C, p, Bh.f); Bh.ramp_from_rest(Bh.f); MatMult(Bh.C, Bh.v, yh);
      MatMultTranspose(Bf.C, p, Bf.f); Bf.ramp_from_rest(Bf.f); MatMult(Bf.C, Bf.v, yf);
      const double d = rel(yh, yf);
      if (g_rank == 0)
        std::cout << "  check halo: ||C_B R_B C_B^T p (halo) - (full B)|| / ||full|| = " << d << std::endl;
      if (d > 1e-12) die("halo R_B differs from full-B R_B: domain of dependence not captured");
      Bf.destroy();
      VecDestroy(&yh); VecDestroy(&yf);
    }
    if (A_explicit && use_halo)
    {
      BLocal Af;
      Af.setup(KA, DA, CA, dinvA, isA_all, nmAs, (int) mA);
      Vec yh, yf;
      VecDuplicate(p, &yh); VecDuplicate(p, &yf);
      MatMultTranspose(Ah.C, p, Ah.f); Ah.ramp_from_rest(Ah.f); MatMult(Ah.C, Ah.v, yh);
      MatMultTranspose(Af.C, p, Af.f); Af.ramp_from_rest(Af.f); MatMult(Af.C, Af.v, yf);
      const double d = rel(yh, yf);
      if (g_rank == 0)
        std::cout << "  check A halo: ||C_A R_A C_A^T p (halo) - (full A)|| / ||full|| = " << d << std::endl;
      if (d > 1e-12) die("A halo R_A differs from full-A R_A: domain of dependence not captured");
      Af.destroy();
      VecDestroy(&yh); VecDestroy(&yf);
    }
    if (has_dense)
    {
      Mat Hd = load_mat(dense_path);
      Vec y;
      VecDuplicate(p, &y);
      MatMult(Hd, p, y);
      const double d = rel(Hp, y);
      if (g_rank == 0)
        std::cout << "  check vs assembled H (" << dense_path << "): ||H_mf p - H p|| / ||H p|| = "
                  << d << std::endl;
      VecDestroy(&y);
      MatDestroy(&Hd);
    }
    VecDestroy(&p); VecDestroy(&q); VecDestroy(&Hp); VecDestroy(&Hq);
  }

  // --------------------------------------------------- preconditioner
  PCtx pctx;
  {
    std::string pm(pcmode);
    pctx.mode = (pm == "exact_p0") ? 3 : (pm == "sparse") ? 2 : (pm == "jacobi") ? 1 : (pm == "none") ? 0 : -1;
    if (pctx.mode < 0) die("-ph_pc must be exact_p0, sparse, jacobi or none");
    if (pctx.mode == 3)
    {
      if (!hc.HB) die("-ph_pc exact_p0 requires -ph_hb_file <hb>");
      Mat HA0 = NULL;
      if (!A_explicit && !A_ext)
        HA0 = compute_exact_HA0_dense(CA, kspA, nmA.gamma * nmA.deltat, hc.yB);
      else if (hc.HF)
        MatConvert(hc.HF, MATMPIDENSE, MAT_INITIAL_MATRIX, &HA0);     // copy (HF stays in H_mult)
      else if (A_ext)
        die("-ph_A ext with -ph_pc exact_p0 requires -ph_hf_file <hf>");
      else
      {
        // explicit A: H_A = C_A R_A C_A^T exactly, by blocked dense ramps on A's halo
        PetscLogDouble th0, th1;
        PetscTime(&th0);
        HA0 = ramp_dense_H(Ah, hc.yB, hf_blk, "H_A");
        PetscTime(&th1);
        const double asA = asym_F(HA0);
        if (g_rank == 0)
          std::cout << "  [P0] explicit H_A (" << L << " x " << L << ", mA " << mA << ") by dense ramps in "
                    << (th1 - th0) << " s, ||H_A - H_A^T||_F / ||H_A||_F = " << asA << std::endl;
        Vec p, y1, y2;                                                   // dense vs live (G2)
        VecDuplicate(hc.yB, &p); VecDuplicate(p, &y1); VecDuplicate(p, &y2);
        PetscRandom rnd;
        PetscRandomCreate(g_comm, &rnd);
        PetscRandomSetSeed(rnd, 20261209);
        PetscRandomSeed(rnd);
        VecSetRandom(p, rnd);
        PetscRandomDestroy(&rnd);
        MatMult(HA0, p, y1);
        MatMultTranspose(Ah.C, p, Ah.f); Ah.ramp_from_rest(Ah.f); MatMult(Ah.C, Ah.v, y2);
        const double err = rel(y1, y2);
        if (g_rank == 0)
          std::cout << "  check dense H_A vs live APPLY: " << err << std::endl;
        if (err > 1e-11) die("dense H_A differs from the live APPLY");
        VecDestroy(&p); VecDestroy(&y1); VecDestroy(&y2);
        if (has_hf_dump) dump_hb_magic(HA0, std::string(hf_dump), (int) mA, 3, nmAs.deltat, asA);
      }
      Mat HB_den = NULL;
      PetscBool is_den = PETSC_FALSE;
      PetscObjectTypeCompareAny((PetscObject) hc.HB, &is_den, MATMPIDENSE, MATSEQDENSE, "");
      if (is_den)
      {
        MatAXPY(HA0, 1.0, hc.HB, SAME_NONZERO_PATTERN);
      }
      else
      {
        MatConvert(hc.HB, MATMPIDENSE, MAT_INITIAL_MATRIX, &HB_den);
        MatAXPY(HA0, 1.0, HB_den, SAME_NONZERO_PATTERN);
        MatDestroy(&HB_den);
      }
      // Explicit symmetry check: NEVER symmetrize silently
      Mat P0T, P0_diff;
      MatTranspose(HA0, MAT_INITIAL_MATRIX, &P0T);
      MatDuplicate(HA0, MAT_COPY_VALUES, &P0_diff);
      MatAXPY(P0_diff, -1.0, P0T, SAME_NONZERO_PATTERN);
      PetscReal nP0, nDiff;
      MatNorm(HA0, NORM_FROBENIUS, &nP0);
      MatNorm(P0_diff, NORM_FROBENIUS, &nDiff);
      const double asym = nDiff / std::max((double) nP0, 1e-300);
      if (g_rank == 0)
        std::cout << "  [P0] exact P0 = H_A^(0) + H_B: ||P0 - P0^T||_F / ||P0||_F = " << asym << std::endl;
      if (asym > 1e-11) die("P0 = H_A^(0) + H_B symmetry check failed!");
      MatAXPY(HA0, 1.0, P0T, SAME_NONZERO_PATTERN);
      MatScale(HA0, 0.5);
      MatDestroy(&P0T); MatDestroy(&P0_diff);

      PetscLogDouble tf0, tf1;
      PetscTime(&tf0);
      MatConvert(HA0, MATSCALAPACK, MAT_INITIAL_MATRIX, &pctx.P);
      MatDestroy(&HA0);
      KSPCreate(g_comm, &pctx.kspP);
      KSPSetOptionsPrefix(pctx.kspP, "php_");
      KSPSetOperators(pctx.kspP, pctx.P, pctx.P);
      KSPSetType(pctx.kspP, KSPPREONLY);
      PC pc;
      KSPGetPC(pctx.kspP, &pc);
      PCSetType(pc, PCCHOLESKY);
      PCFactorSetMatSolverType(pc, MATSOLVERSCALAPACK);
      KSPSetFromOptions(pctx.kspP);
      KSPSetUp(pctx.kspP);
      PetscTime(&tf1);
      // Bridge PETSc 1D vector layout (hc.yB) <-> ScaLAPACK 2D block-cyclic layout (pctx.P)
      MatCreateVecs(pctx.P, &pctx.sy, &pctx.sx);
      {
        PetscInt p0, p1, q0, q1;
        IS is_p, is_q;
        VecGetOwnershipRange(hc.yB, &p0, &p1);
        ISCreateStride(g_comm, p1 - p0, p0, 1, &is_p);
        VecScatterCreate(hc.yB, is_p, pctx.sx, is_p, &pctx.sc_to_p);
        ISDestroy(&is_p);
        VecGetOwnershipRange(pctx.sy, &q0, &q1);
        ISCreateStride(g_comm, q1 - q0, q0, 1, &is_q);
        VecScatterCreate(pctx.sy, is_q, hc.yB, is_q, &pctx.sc_from_p);
        ISDestroy(&is_q);
      }
      pctx.mode = 2; // P_apply calls KSPSolve(pctx.kspP, sx, sy) via scatter
      if (g_rank == 0)
        std::cout << "  [P0] ScaLAPACK distributed dense Cholesky factored " << L << " x " << L
                  << " in " << (tf1 - tf0) << " s" << std::endl;
    }
    else if (pctx.mode > 0)
    {
      Vec dAp = NULL;
      if (A_ext)
      {
        VecDuplicate(dinvA, &dAp);
        VecCopy(dinvA, dAp);
      }
      else
      {
        MatCreateVecs(MtA, &dAp, NULL);
        if (std::string(pcA) == "lump")
        {
          // row sums of M_A = Mtilde_A - beta dT^2 K_A - gamma dT D_A
          Vec one;
          VecDuplicate(dAp, &one);
          VecSet(one, 1.0);
          Mat MA;
          MatDuplicate(MtA, MAT_COPY_VALUES, &MA);
          MatAXPY(MA, -nmAs.beta * nmAs.deltat * nmAs.deltat, KA, DIFFERENT_NONZERO_PATTERN);
          if (DA) MatAXPY(MA, -nmAs.gamma * nmAs.deltat, DA, DIFFERENT_NONZERO_PATTERN);
          MatMult(MA, one, dAp);
          MatDestroy(&MA);
          VecDestroy(&one);
        }
        else if (std::string(pcA) == "diag")
          MatGetDiagonal(MtA, dAp);
        else
          die("-ph_pc_A must be diag or lump");
        VecReciprocal(dAp);
      }
      Mat PA = cdct(CA, dAp), PB = cdct(CB, dinvB);
      // implicit A: gA dT; explicit/ext A (ramp of mA steps): gA dt_A (mA + 1) / 2, as for B
      MatScale(PA, (A_explicit || A_ext) ? nmAs.gamma * nmAs.deltat * 0.5 * (mA + 1.0) : nmA.gamma * nmA.deltat);
      MatAXPY(PA, nmB.gamma * nmB.deltat * 0.5 * (m + 1.0), PB, DIFFERENT_NONZERO_PATTERN);
      pctx.P = PA;
      MatDestroy(&PB);
      VecDestroy(&dAp);
      if (pctx.mode == 2)
      {
        KSPCreate(g_comm, &pctx.kspP);
        KSPSetOptionsPrefix(pctx.kspP, "php_");
        KSPSetOperators(pctx.kspP, pctx.P, pctx.P);
        KSPSetType(pctx.kspP, KSPPREONLY);
        PC pc;
        KSPGetPC(pctx.kspP, &pc);
        PCSetType(pc, PCCHOLESKY);
        PCFactorSetMatSolverType(pc, MATSOLVERMUMPS);
        KSPSetFromOptions(pctx.kspP);
        KSPSetUp(pctx.kspP);
      }
      else
      {
        MatCreateVecs(pctx.P, &pctx.dinv, NULL);
        MatGetDiagonal(pctx.P, pctx.dinv);
        VecReciprocal(pctx.dinv);
      }
      MatInfo info;
      MatGetInfo(pctx.P, MAT_GLOBAL_SUM, &info);
      if (g_rank == 0)
        std::cout << "  preconditioner P: " << L << " x " << L << ", nnz " << (long) info.nz_used
                  << " (" << 100.0 * info.nz_used / ((double) L * L) << " % dense)" << std::endl;
    }
  }

  KSP kspH;
  KSPCreate(g_comm, &kspH);
  KSPSetOptionsPrefix(kspH, "h_");
  KSPSetOperators(kspH, H, H);
  KSPSetType(kspH, KSPCG);
  {
    PC pc;
    KSPGetPC(kspH, &pc);
    PCSetType(pc, PCSHELL);
    PCShellSetContext(pc, &pctx);
    PCShellSetApply(pc, P_apply);
    PCShellSetName(pc, "PH mediator preconditioner");
  }
  KSPSetTolerances(kspH, rtol, 0.0, PETSC_DEFAULT, 2000);
  KSPSetInitialGuessNonzero(kspH, PETSC_TRUE);
  KSPSetResidualHistory(kspH, NULL, PETSC_DECIDE, PETSC_TRUE);
  KSPSetFromOptions(kspH);
  {
    KSPType kt;
    KSPGetType(kspH, &kt);
    // converge on the true (unpreconditioned) residual of the interface problem
    if (std::string(kt) == KSPCG || std::string(kt) == KSPFCG)
      KSPSetNormType(kspH, KSP_NORM_UNPRECONDITIONED);
    if (g_rank == 0) std::cout << "  interface Krylov solver: " << kt << std::endl;
  }

  PetscTime(&t_now);
  if (g_rank == 0) std::cout << "  setup done in " << t_now - t_start << " s\n" << std::endl;

  // ------------------------------------------------------- state
  Vec uA = NULL, vA = NULL, aA = NULL, uAp = NULL, vAp = NULL, rA = NULL, tA2 = NULL, wA = NULL;
  if (!A_ext)
  {
    MatCreateVecs(MtA, &uA, NULL);
    for (Vec* w : {&vA, &aA, &uAp, &vAp, &rA, &tA2, &wA}) VecDuplicate(uA, w);
    for (Vec w : {uA, vA, aA}) VecZeroEntries(w);
  }
  // explicit A: source force (now / previous sub-step), C_A^T Lambda^0 and ^m,
  // work vectors for the source work W_src and the G5 superposition replay
  Vec fsA = NULL, fsAp = NULL, lamA0 = NULL, lamAm = NULL, uOld = NULL, du = NULL, FA = NULL;
  Vec uS = NULL, vS = NULL, aS = NULL;
  double W_src = 0.0;
  if (A_explicit)
  {
    for (Vec* w : {&fsA, &fsAp, &lamA0, &lamAm, &uOld, &du, &FA, &uS, &vS, &aS}) VecDuplicate(uA, w);
    VecZeroEntries(fsAp);
    add_src(0.0, fsAp);                                   // f(0); A starts at rest: a0 = M^-1 f(0)
    VecPointwiseMult(aA, dinvA, fsAp);
    VecZeroEntries(lamA0);
  }
  // one explicit sub-step of A (dt_A, beta_A = 0) under the total force F
  auto stepA = [&](Vec u, Vec v, Vec a, Vec F) {
    const double h = nmAs.deltat;
    VecCopy(u, uAp); VecAXPY(uAp, h, v); VecAXPY(uAp, (0.5 - nmAs.beta) * h * h, a);
    VecCopy(v, vAp); VecAXPY(vAp, (1.0 - nmAs.gamma) * h, a);
    MatMult(KA, uAp, rA); VecAYPX(rA, -1.0, F);
    if (DA) { MatMult(DA, vAp, tA2); VecAXPY(rA, -1.0, tA2); }
    VecPointwiseMult(a, dinvA, rA);
    VecWAXPY(u, nmAs.beta * h * h, a, uAp);
    VecWAXPY(v, nmAs.gamma * h, a, vAp);
  };
  Vec uB = NULL, vB = NULL, aB = NULL, upB = NULL, vpB = NULL, rB = NULL, tB = NULL, lamB = NULL, fB = NULL;
  if (!use_sem3d)
  {
    MatCreateVecs(MtB, &uB, NULL);
    for (Vec* w : {&vB, &aB, &upB, &vpB, &rB, &tB, &lamB, &fB}) VecDuplicate(uB, w);
    for (Vec w : {uB, vB, aB}) VecZeroEntries(w);
  }

  Vec lam, lam0, lamm1, neg_lam, b, b0, bm1, x0, Hx0, gapv, cav, d, Hd;
  VecDuplicate(hc.yB, &lam);
  for (Vec* w : {&lam0, &lamm1, &neg_lam, &b, &b0, &bm1, &x0, &Hx0, &gapv, &cav, &d, &Hd}) VecDuplicate(lam, w);
  for (Vec w : {lam, lam0, lamm1, neg_lam, b0, bm1}) VecZeroEntries(w);
  int n_hist = 0;
  std::deque<Vec> W, HW;

  std::ofstream fgap, fcg, fsem, fenA, fg5;
  if (g_rank == 0)
  {
    if (A_explicit || A_ext)
    {
      fenA.open(outdir + "/ph_energy_A.dat");
      fenA.precision(15);
      fenA << "# step t E_A_kin E_A_pot E_A W_src(cumulative)" << std::endl;
      fenA << "0 0 0 0 0 0" << std::endl;
    }
    if (g5_every > 0)
    {
      fg5.open(outdir + "/ph_g5.dat");
      fg5.precision(6);
      fg5 << "# step rel_u rel_v rel_a  (FREE + halo correction vs one-shot sub-cycle with the total interface force)" << std::endl;
    }
    fgap.open(outdir + "/ph_gap.dat");
    fgap.precision(10);
    fcg.open(outdir + "/ph_cg.dat");
    fcg << "# step its guess_resid(rel) final_resid(rel) H_products recycle_dim wall_s" << std::endl;
    if (use_sem3d)
    {
      fsem.open(outdir + "/sem3d_B_stats.dat");
      fsem.precision(15);
      fsem << "# step t E_B_kin E_B_pot E_B bandB_vx max_uB max_vB" << std::endl;
      fsem << "0 0 0 0 0 0 0 0" << std::endl;
    }
  }
  auto out = [&](int idx) {
    const std::string R = outdir + "/results/";
    if (!A_ext)
    {
      write_vec(uA, R + "disp_A_" + std::to_string(idx) + ".petscvec");
      write_vec(vA, R + "speed_A_" + std::to_string(idx) + ".petscvec");
    }
    if (!use_sem3d)
    {
      write_vec(uB, R + "disp_B_" + std::to_string(idx) + ".petscvec");
      write_vec(vB, R + "speed_B_" + std::to_string(idx) + ".petscvec");
    }
  };
  if (out_every > 0) out(0);

  // Newmark step of a full model: (u,v,a) <- step under rhs F, solver S
  auto newmark_B_full = [&](Vec F) {
    VecCopy(uB, upB); VecAXPY(upB, nmB.deltat, vB); VecAXPY(upB, (0.5 - nmB.beta) * nmB.deltat * nmB.deltat, aB);
    VecCopy(vB, vpB); VecAXPY(vpB, (1.0 - nmB.gamma) * nmB.deltat, aB);
    MatMult(KB, upB, rB); VecAYPX(rB, -1.0, F);
    if (DB) { MatMult(DB, vpB, tB); VecAXPY(rB, -1.0, tB); }
    if (kspB) KSPSolve(kspB, rB, aB);
    else      VecPointwiseMult(aB, dinvB, rB);
    VecWAXPY(uB, nmB.beta * nmB.deltat * nmB.deltat, aB, upB);
    VecWAXPY(vB, nmB.gamma * nmB.deltat, aB, vpB);
  };

  long total_its = 0;
  PetscLogDouble t_loop0;
  PetscTime(&t_loop0);

  for (int n = 0; n < nsteps; ++n)
  {
    PetscLogDouble ts;
    PetscTime(&ts);
    const double t0 = n * nmA.deltat;

    // ---------------- FREE A & FREE B (overlapped concurrently in MPMD mode!)
    if (A_ext)     extA.free_start(n);
    if (use_sem3d) semB.free_start(n);

    const bool g5_now = g5_every > 0 && ((n + 1) % g5_every == 0);
    if (A_ext)
    {
      // extA runs concurrently with semB / in-process B
    }
    else if (A_explicit)
    {
      // FREE A: mA explicit sub-steps, source at t_j, interface -(1 - j/mA) C_A^T Lambda^0
      MatMultTranspose(CA, lam0, lamA0);
      if (g5_now) { VecCopy(uA, uS); VecCopy(vA, vS); VecCopy(aA, aS); }
      for (int j = 1; j <= mA; ++j)
      {
        VecZeroEntries(fsA);
        add_src(t0 + j * nmAs.deltat, fsA);
        VecCopy(fsA, FA);
        VecAXPY(FA, -(1.0 - (double) j / (double) mA), lamA0);
        VecCopy(uA, uOld);
        stepA(uA, vA, aA, FA);
        // W_src += (f_{j-1} + f_j)/2 . (u_j - u_{j-1})   (exact on the corrected path:
        // the band correction lives on A's halo, where S has no rows - envelope check)
        VecWAXPY(du, -1.0, uOld, uA);
        VecAXPY(fsAp, 1.0, fsA);
        PetscScalar w;
        VecDot(fsAp, du, &w);
        W_src += 0.5 * PetscRealPart(w);
        VecCopy(fsA, fsAp);
      }
    }
    else
    {
    // FREE A: one implicit step, physical load at t_{n+1}
    VecCopy(uA, uAp); VecAXPY(uAp, nmA.deltat, vA); VecAXPY(uAp, (0.5 - nmA.beta) * nmA.deltat * nmA.deltat, aA);
    VecCopy(vA, vAp); VecAXPY(vAp, (1.0 - nmA.gamma) * nmA.deltat, aA);
    MatMult(KA, uAp, rA); VecScale(rA, -1.0);
    if (DA) { MatMult(DA, vAp, tA2); VecAXPY(rA, -1.0, tA2); }
    add_src(t0 + nmA.deltat, rA);
    KSPSolve(kspA, rA, aA);
    VecWAXPY(uA, nmA.beta * nmA.deltat * nmA.deltat, aA, uAp);
    VecWAXPY(vA, nmA.gamma * nmA.deltat, aA, vAp);
    }

    // FREE B: wait for SEM3D (or run libMesh B); wait for extA if MPMD A
    if (use_sem3d)
      semB.free_wait(gapv);
    else
    {
      MatMultTranspose(CB, lam0, lamB);
      for (int j = 1; j <= m; ++j)
      {
        VecCopy(modalB, fB);
        VecScale(fB, serB.at(t0 + j * nmB.deltat));
        VecAXPY(fB, 1.0 - (double) j / m, lamB);
        newmark_B_full(fB);
      }
      MatMult(CB, vB, gapv);
    }

    // ---------------- interface problem  H Lambda = b = C_A v_A - C_B v_B
    if (A_ext)
      extA.free_wait(b);
    else
      MatMult(CA, vA, b);
    VecAXPY(b, -1.0, gapv);
    PetscReal nb;
    VecNorm(b, NORM_2, &nb);

    // warm start: x0 = 2 Lambda^0 - Lambda^-1.  Its H-product 2 b^0 - b^-1 is
    // only an ESTIMATE (each b^k = H Lambda^k to rtol): it is used to build the
    // guess, never to decide convergence - KSPSolve always runs and measures
    // the true residual b - H x0 at iteration 0.
    if (n_hist >= 2)
    { VecAXPBYPCZ(x0, 2.0, -1.0, 0.0, lam0, lamm1); VecAXPBYPCZ(Hx0, 2.0, -1.0, 0.0, b0, bm1); }
    else if (n_hist == 1)
    { VecCopy(lam0, x0); VecCopy(b0, Hx0); }
    else
    { VecZeroEntries(x0); VecZeroEntries(Hx0); }

    // recycling: Galerkin projection on span(W), W'HW = I, modified Gram-Schmidt
    // on the residual estimate (HW is exact: every column was formed by H)
    VecWAXPY(d, -1.0, Hx0, b);
    for (size_t i = 0; i < W.size(); ++i)
    {
      PetscScalar c;
      VecDot(W[i], d, &c);
      VecAXPY(x0, c, W[i]);
      VecAXPY(d, -c, HW[i]);
    }

    VecCopy(x0, lam);
    PetscInt its = 0;
    PetscReal nr0 = 0.0, nrf = 0.0;
    if (nb > 0)
    {
      // PETSc's default test is ||b - H x|| <= rtol ||b|| (baseline ||b||)
      KSPSolve(kspH, b, lam);
      KSPConvergedReason reason;
      KSPGetConvergedReason(kspH, &reason);
      KSPGetIterationNumber(kspH, &its);
      KSPGetResidualNorm(kspH, &nrf);
      const PetscReal* hist;
      PetscInt nhist;
      KSPGetResidualHistory(kspH, &hist, &nhist);
      nr0 = nhist > 0 ? hist[0] : nrf;          // TRUE residual of the guess
      if (reason < 0) die("interface CG diverged at step " + std::to_string(n + 1)
                          + " (reason " + std::to_string((int) reason) + ")");

      // add the increment to the recycle space, with an EXACT H-product
      // (one extra H application per step), MGS twice in the H-inner product,
      // and a relative guard against increments that are only solver noise
      if (recycle_max > 0 && its > 0)
      {
        VecWAXPY(d, -1.0, x0, lam);
        for (int pass = 0; pass < 2; ++pass)
          for (size_t i = 0; i < W.size(); ++i)
          {
            PetscScalar c;
            VecDot(HW[i], d, &c);
            VecAXPY(d, -c, W[i]);
          }
        MatMult(H, d, Hd);
        PetscScalar dHd, lamb;
        VecDot(d, Hd, &dHd);
        VecDot(lam, b, &lamb);                   // ~ ||Lambda||_H^2
        if (PetscRealPart(dHd) > recycle_tol * std::abs(PetscRealPart(lamb)))
        {
          const double s = 1.0 / std::sqrt(PetscRealPart(dHd));
          Vec w, hw;
          VecDuplicate(d, &w); VecDuplicate(d, &hw);
          VecCopy(d, w); VecScale(w, s);
          VecCopy(Hd, hw); VecScale(hw, s);
          if ((PetscInt) W.size() >= recycle_max)
          { VecDestroy(&W.front()); VecDestroy(&HW.front()); W.pop_front(); HW.pop_front(); }
          W.push_back(w); HW.push_back(hw);
        }
      }
    }
    total_its += its;

    // ---------------- CORRECT A & CORRECT B (overlapped concurrently in MPMD mode!)
    double sem_stats[6] = {0, 0, 0, 0, 0, 0};
    double extA_stats[6] = {0, 0, 0, 0, 0, 0};
    if (A_ext)
    {
      VecCopy(lam, neg_lam);
      VecScale(neg_lam, -1.0);
      extA.correct_start(neg_lam);
    }
    if (use_sem3d) semB.correct_start(lam);

    if (A_ext)
    {
      // extA corrects concurrently with semB / in-process B
    }
    else if (A_explicit)
    {
      // CORRECT A: response to the ramp -(j/mA) C_A^T Lambda^m from rest, on A's halo
      MatMultTranspose(Ah.C, lam, Ah.f);
      Ah.ramp_from_rest(Ah.f);
      Vec sub;
      VecGetSubVector(uA, isA_halo, &sub); VecAXPY(sub, -1.0, Ah.u); VecRestoreSubVector(uA, isA_halo, &sub);
      VecGetSubVector(vA, isA_halo, &sub); VecAXPY(sub, -1.0, Ah.v); VecRestoreSubVector(vA, isA_halo, &sub);
      VecGetSubVector(aA, isA_halo, &sub); VecAXPY(sub, -1.0, Ah.a); VecRestoreSubVector(aA, isA_halo, &sub);
    }
    else
    {
    MatMultTranspose(CA, lam, rA);
    KSPSolve(kspA, rA, wA);
    VecAXPY(uA, -nmA.beta * nmA.deltat * nmA.deltat, wA);
    VecAXPY(vA, -nmA.gamma * nmA.deltat, wA);
    VecAXPY(aA, -1.0, wA);
    }

    if (use_sem3d)
      semB.correct_wait(gapv, sem_stats);
    else
    {
      MatMultTranspose(Bh.C, lam, Bh.f);
      Bh.ramp_from_rest(Bh.f);
      {
        Vec sub;
        VecGetSubVector(uB, is_halo, &sub); VecAXPY(sub, 1.0, Bh.u); VecRestoreSubVector(uB, is_halo, &sub);
        VecGetSubVector(vB, is_halo, &sub); VecAXPY(sub, 1.0, Bh.v); VecRestoreSubVector(vB, is_halo, &sub);
        VecGetSubVector(aB, is_halo, &sub); VecAXPY(sub, 1.0, Bh.a); VecRestoreSubVector(aB, is_halo, &sub);
      }
      MatMult(CB, vB, gapv);
    }

    // ---------------- G5: replay the step as ONE sub-cycle under the total interface
    // force -[(1 - j/mA) Lambda^0 + (j/mA) Lambda^m] C_A^T and compare with FREE +
    // halo correction (the three-hook contract: linearity + halo sufficiency)
    if (A_explicit && g5_now)
    {
      MatMultTranspose(CA, lam, lamAm);
      Vec u2, v2, a2;
      VecDuplicate(uA, &u2); VecDuplicate(uA, &v2); VecDuplicate(uA, &a2);
      VecCopy(uS, u2); VecCopy(vS, v2); VecCopy(aS, a2);
      for (int j = 1; j <= mA; ++j)
      {
        const double w1 = (double) j / (double) mA;
        VecZeroEntries(FA);
        add_src(t0 + j * nmAs.deltat, FA);
        VecAXPY(FA, -(1.0 - w1), lamA0);
        VecAXPY(FA, -w1, lamAm);
        stepA(u2, v2, a2, FA);
      }
      const double eu = rel(uA, u2), ev = rel(vA, v2), ea = rel(aA, a2);
      if (g_rank == 0)
      {
        fg5 << n + 1 << " " << eu << " " << ev << " " << ea << std::endl;
        std::printf("  G5 step %d: rel diff u %.2e  v %.2e  a %.2e\n", n + 1, eu, ev, ea);
      }
      VecDestroy(&u2); VecDestroy(&v2); VecDestroy(&a2);
    }
    if (A_explicit)
    {
      PetscScalar ek, ep;
      VecPointwiseMult(du, dA, vA);
      VecDot(du, vA, &ek);
      MatMult(KA, uA, du);
      VecDot(du, uA, &ep);
      if (g_rank == 0)
        fenA << n + 1 << " " << (n + 1) * nmA.deltat << " " << 0.5 * PetscRealPart(ek) << " "
             << 0.5 * PetscRealPart(ep) << " " << 0.5 * PetscRealPart(ek + ep) << " " << W_src << std::endl;
    }

    if (A_ext)
    {
      extA.correct_wait(cav, extA_stats);
      if (g_rank == 0)
        fenA << n + 1 << " " << (n + 1) * nmA.deltat << " " << extA_stats[0] << " "
             << extA_stats[1] << " " << (extA_stats[0] + extA_stats[1]) << " " << extA_stats[5] << std::endl;
    }

    // ---------------- corrected gap, history
    if (!A_ext) MatMult(CA, vA, cav);
    VecAYPX(gapv, -1.0, cav);
    PetscReal ng, nc;
    VecNorm(gapv, NORM_2, &ng);
    VecNorm(cav, NORM_2, &nc);
    VecCopy(lam0, lamm1); VecCopy(lam, lam0);
    VecCopy(b0, bm1);     VecCopy(b, b0);
    n_hist = std::min(n_hist + 1, 2);

    if (out_every > 0 && (n + 1) % out_every == 0) out((n + 1) * m);
    PetscLogDouble te;
    PetscTime(&te);
    if (g_rank == 0)
    {
      fgap << n + 1 << " " << ng << " " << nc << std::endl;
      fcg << n + 1 << " " << its << " " << (nb > 0 ? nr0 / nb : 0.0) << " "
          << (nb > 0 ? nrf / nb : 0.0) << " " << hc.n_apply << " " << W.size() << " "
          << te - ts << std::endl;
      if (use_sem3d)
        fsem << n + 1 << " " << (n + 1) * nmA.deltat << " "
             << sem_stats[0] << " " << sem_stats[1] << " " << sem_stats[5] << " "
             << sem_stats[2] << " " << sem_stats[3] << " " << sem_stats[4] << std::endl;
      std::printf("  step %3d  t = %.4f  CG its %3d  guess %.2e -> %.2e   gap/|C_A v_A| %.2e   %.2f s\n",
                  n + 1, (n + 1) * nmA.deltat, (int) its, nb > 0 ? nr0 / nb : 0.0,
                  nb > 0 ? nrf / nb : 0.0, nc > 0 ? ng / nc : 0.0, te - ts);
      std::fflush(stdout);
    }
  }

  PetscTime(&t_now);
  if (g_rank == 0)
    std::cout << "\n[PH-mf] " << nsteps << " coarse steps in " << t_now - t_loop0
              << " s (setup " << t_loop0 - t_start << " s), " << total_its
              << " CG iterations, " << hc.n_apply << " H products" << std::endl;

  if (A_ext)     extA.stop();
  if (use_sem3d) semB.stop();

  // ------------------------------------------------------- clean up
  for (Vec& w : W) VecDestroy(&w);
  for (Vec& w : HW) VecDestroy(&w);
  for (Vec* w : {&uA, &vA, &aA, &uAp, &vAp, &rA, &tA2, &wA, &uB, &vB, &aB, &upB, &vpB, &rB, &tB, &lamB, &fB,
                 &lam, &lam0, &lamm1, &neg_lam, &b, &b0, &bm1, &x0, &Hx0, &gapv, &cav, &d, &Hd,
                 &hc.tA, &hc.sA, &hc.yB, &dB, &dinvB, &modalA, &modalB,
                 &fsA, &fsAp, &lamA0, &lamAm, &uOld, &du, &FA, &uS, &vS, &aS, &dA, &dinvA})
    if (*w) VecDestroy(w);
  if (A_ext)      extA.destroy();
  if (A_explicit) Ah.destroy();
  if (isA_all) ISDestroy(&isA_all);
  if (isA_halo) ISDestroy(&isA_halo);
  if (hc.HF) MatDestroy(&hc.HF);
  srcA.destroy();
  if (use_sem3d) semB.destroy();
  else           Bh.destroy();
  KSPDestroy(&kspH);
  if (kspA) KSPDestroy(&kspA);
  if (kspB) KSPDestroy(&kspB);
  if (pctx.sc_to_p) VecScatterDestroy(&pctx.sc_to_p);
  if (pctx.sc_from_p) VecScatterDestroy(&pctx.sc_from_p);
  if (pctx.sx) VecDestroy(&pctx.sx);
  if (pctx.sy) VecDestroy(&pctx.sy);
  if (pctx.kspP) KSPDestroy(&pctx.kspP);
  if (pctx.P) MatDestroy(&pctx.P);
  if (pctx.dinv) VecDestroy(&pctx.dinv);
  if (hc.HB) MatDestroy(&hc.HB);
  MatDestroy(&H);
  for (Mat* M : {&MtA, &KA, &MtB, &KB, &CA, &CB}) if (*M) MatDestroy(M);
  if (DA) MatDestroy(&DA);
  if (DB) MatDestroy(&DB);
  if (is_all) ISDestroy(&is_all);
  if (is_halo) ISDestroy(&is_halo);
  return 0;
}

int main(int argc, char** argv)
{
  bool use_sem3d = false, use_extA = false;
  int f_leader = -1;
  for (int i = 1; i + 1 < argc; ++i)
  {
    if (std::string(argv[i]) == "-ph_B" && std::string(argv[i + 1]) == "sem3d") use_sem3d = true;
    if (std::string(argv[i]) == "-ph_A" && std::string(argv[i + 1]) == "ext")   use_extA  = true;
    if (std::string(argv[i]) == "-ph_F_leader") f_leader = std::atoi(argv[i + 1]);
  }

  if (!use_sem3d && !use_extA)
    return run_ph(argc, argv, MPI_COMM_WORLD, false, MPI_COMM_NULL, false, MPI_COMM_NULL);

  MPI_Init(&argc, &argv);
  int wrank = 0, wsize = 1;
  MPI_Comm_rank(MPI_COMM_WORLD, &wrank);
  MPI_Comm_size(MPI_COMM_WORLD, &wsize);

  MPI_Comm carl_comm = MPI_COMM_NULL, inter_comm = MPI_COMM_NULL, inter_comm_A = MPI_COMM_NULL;
  MPI_Comm_split(MPI_COMM_WORLD, 0, wrank, &carl_comm);
  int carl_leader = wsize, sem_leader = wsize;
  MPI_Allreduce(&wrank, &carl_leader, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
  MPI_Allreduce(&wsize, &sem_leader,  1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
  if (use_sem3d)
    MPI_Intercomm_create(carl_comm, 0, MPI_COMM_WORLD, sem_leader, 777, &inter_comm);
  if (use_extA)
  {
    if (f_leader < 0 || f_leader >= wsize)
    {
      if (wrank == 0) std::cerr << "[PH-mf] ERROR: -ph_A ext requires valid -ph_F_leader <rank>\n";
      MPI_Abort(MPI_COMM_WORLD, 4);
    }
    MPI_Intercomm_create(carl_comm, 0, MPI_COMM_WORLD, f_leader, 778, &inter_comm_A);
  }

  int rc = run_ph(argc, argv, carl_comm, use_sem3d, inter_comm, use_extA, inter_comm_A);

  MPI_Barrier(carl_comm);
  if (inter_comm_A != MPI_COMM_NULL) MPI_Comm_free(&inter_comm_A);
  if (inter_comm   != MPI_COMM_NULL) MPI_Comm_free(&inter_comm);
  MPI_Comm_free(&carl_comm);
  MPI_Finalize();
  return rc;
}
