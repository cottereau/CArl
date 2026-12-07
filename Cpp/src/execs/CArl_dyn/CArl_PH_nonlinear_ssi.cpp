// ===========================================================================
//  Track I - Phase 3: Nonlinear Model A (libMesh Elastoplastic Soil & Building)
//  coupled to Linear SEM3D Crust (Model B) via Exact Newton-Schur Time-PH.
//
//  - Arlequin band (alpha_A < 0.99) and SEM3D crust + halo remain strictly linear,
//    reusing precomputed hb_sem.bin and fixed exact ScaLAPACK P0 = H_A^(0) + H_B.
//  - Subdomain 100 (soil core, alpha_A >= 0.99): Elastic, J2 (iso+kin), or
//    Associative Drucker-Prager (with optional self-equilibrated K0 geostatic preload).
//  - Subdomain 101 (building): Elastic or J2 (iso+kin hardening).
//  - Startup gates: FD tangent verification (< 1e-6), libMesh K_nl_0 vs KA (< 1e-12),
//    2-vector precomputed vs live SEM3D H_B (< 1e-11), exact P0 symmetry (< 1e-11).
// ===========================================================================
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <sys/stat.h>
#include <tuple>
#include <vector>

#include <mpi.h>
#include <petscksp.h>
#include <petscmat.h>
#include <petscsys.h>
#include <petscvec.h>

#include "carl_headers.h"
#include "CArl_loop_dyn.h"
#include "carl_loop_dyn_force_parser.h"
#include "carl_loop_dyn_input_parser.h"
#include "weight_parameter_function.h"
#include "libmesh/elem.h"
#include "libmesh/fe.h"
#include "libmesh/mesh.h"
#include "libmesh/node.h"
#include "libmesh/quadrature_gauss.h"

#include "ph_nonlinear_material.h"

namespace
{
MPI_Comm g_comm = MPI_COMM_WORLD;
int g_rank = 0;

void die(const std::string& msg)
{
  if (g_rank == 0) std::cerr << "\n[PH-NL] ERROR: " << msg << std::endl;
  MPI_Abort(MPI_COMM_WORLD, 1);
}

bool exists(const std::string& p) { struct stat s; return ::stat(p.c_str(), &s) == 0; }
bool mkdir_p(const std::string& p)
{
  std::string cur;
  for (size_t i = 0; i < p.size(); ++i)
  {
    cur.push_back(p[i]);
    if (p[i] == '/' || i + 1 == p.size())
      if (!cur.empty() && cur != "/") ::mkdir(cur.c_str(), 0755);
  }
  return exists(p);
}

Mat load_mat(const std::string& p)
{
  if (!exists(p)) die("missing matrix: " + p);
  Mat M;
  PetscViewer v;
  PetscViewerBinaryOpen(g_comm, p.c_str(), FILE_MODE_READ, &v);
  MatCreate(g_comm, &M);
  MatSetType(M, MATMPIAIJ);
  MatLoad(M, v);
  PetscViewerDestroy(&v);
  return M;
}

Vec load_vec(const std::string& p)
{
  if (!exists(p)) die("missing vector: " + p);
  Vec x;
  PetscViewer v;
  PetscViewerBinaryOpen(g_comm, p.c_str(), FILE_MODE_READ, &v);
  VecCreate(g_comm, &x);
  VecSetType(x, VECMPI);
  VecLoad(x, v);
  PetscViewerDestroy(&v);
  return x;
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

struct Series
{
  std::vector<double> t, v;
  void read(const std::string& p)
  {
    std::ifstream f(p);
    if (!f) die("cannot open time series: " + p);
    std::string line;
    while (std::getline(f, line))
    {
      auto c = line.find('#');
      if (c != std::string::npos) line.resize(c);
      std::istringstream ss(line);
      double ti, vi;
      if (ss >> ti >> vi) { t.push_back(ti); v.push_back(vi); }
    }
    if (t.size() < 2) die("time series too short: " + p);
  }
  double at(double x) const
  {
    if (x <= t.front()) return v.front();
    if (x >= t.back())  return v.back();
    auto it = std::lower_bound(t.begin(), t.end(), x);
    size_t i = (size_t) (it - t.begin());
    if (i == 0) return v[0];
    double s = (x - t[i - 1]) / (t[i] - t[i - 1]);
    return (1.0 - s) * v[i - 1] + s * v[i];
  }
};

// --------------------------------------------------- MPMD SEM3D client (exact protocol)
struct Sem3DB
{
  MPI_Comm ic = MPI_COMM_NULL;
  int L = 0;
  std::vector<double> buf;
  VecScatter sc = NULL;
  Vec seq = NULL;

  void setup(MPI_Comm inter, Vec proto)
  {
    ic = inter;
    PetscInt gL;
    VecGetSize(proto, &gL);
    L = (int) gL;
    VecScatterCreateToZero(proto, &sc, &seq);
    if (g_rank == 0) buf.resize((size_t) L);
  }
  void to_buf(Vec v)
  {
    VecScatterBegin(sc, v, seq, INSERT_VALUES, SCATTER_FORWARD);
    VecScatterEnd(sc, v, seq, INSERT_VALUES, SCATTER_FORWARD);
    if (g_rank == 0)
    {
      const PetscScalar* a;
      VecGetArrayRead(seq, &a);
      for (int i = 0; i < L; ++i) buf[(size_t) i] = PetscRealPart(a[i]);
      VecRestoreArrayRead(seq, &a);
    }
  }
  void from_buf(Vec v)
  {
    if (g_rank == 0)
    {
      PetscScalar* a;
      VecGetArrayWrite(seq, &a);
      for (int i = 0; i < L; ++i) a[i] = buf[(size_t) i];
      VecRestoreArrayWrite(seq, &a);
    }
    VecScatterBegin(sc, seq, v, INSERT_VALUES, SCATTER_REVERSE);
    VecScatterEnd(sc, seq, v, INSERT_VALUES, SCATTER_REVERSE);
  }
  void handshake(double dt_B, int m_B)
  {
    int32_t info[3] = {0, 0, 0};
    double dt_s = 0.0;
    if (g_rank == 0)
    {
      MPI_Recv(info, 3, MPI_INT, 0, 100, ic, MPI_STATUS_IGNORE);
      MPI_Recv(&dt_s, 1, MPI_DOUBLE, 0, 101, ic, MPI_STATUS_IGNORE);
    }
    MPI_Bcast(info, 3, MPI_INT, 0, g_comm);
    MPI_Bcast(&dt_s, 1, MPI_DOUBLE, 0, g_comm);
    if (info[0] != L) die("SEM3D L mismatch");
    if (info[2] != m_B) die("SEM3D m mismatch");
    if (std::abs(dt_s - dt_B) > 1e-12 * dt_B) die("SEM3D dt mismatch");
    if (g_rank == 0)
    {
      const int ncols = 3 * info[1];
      std::vector<double> md((size_t) ncols);
      MPI_Recv(md.data(), ncols, MPI_DOUBLE, 0, 102, ic, MPI_STATUS_IGNORE);
      std::cout << "  [MPMD] SEM3D handshake OK: L = " << info[0] << ", band_nodes = " << info[1]
                << ", m = " << info[2] << ", dt = " << dt_s << std::endl;
    }
  }
  void free_start(int step_n)
  {
    if (g_rank == 0)
    {
      int32_t cmd = 1, sn = (int32_t) step_n;
      MPI_Send(&cmd, 1, MPI_INT, 0, 200, ic);
      MPI_Send(&sn, 1, MPI_INT, 0, 201, ic);
    }
  }
  void free_wait(Vec y)
  {
    if (g_rank == 0) MPI_Recv(buf.data(), L, MPI_DOUBLE, 0, 202, ic, MPI_STATUS_IGNORE);
    from_buf(y);
  }
  void apply(Vec p, Vec y)
  {
    to_buf(p);
    if (g_rank == 0)
    {
      int32_t cmd = 2;
      MPI_Send(&cmd, 1, MPI_INT, 0, 200, ic);
      MPI_Send(buf.data(), L, MPI_DOUBLE, 0, 203, ic);
      MPI_Recv(buf.data(), L, MPI_DOUBLE, 0, 204, ic, MPI_STATUS_IGNORE);
    }
    from_buf(y);
  }
  void correct(Vec lam, Vec y_corr, double stats[6])
  {
    to_buf(lam);
    if (g_rank == 0)
    {
      int32_t cmd = 3;
      MPI_Send(&cmd, 1, MPI_INT, 0, 200, ic);
      MPI_Send(buf.data(), L, MPI_DOUBLE, 0, 205, ic);
      MPI_Recv(buf.data(), L, MPI_DOUBLE, 0, 206, ic, MPI_STATUS_IGNORE);
      MPI_Recv(stats, 6, MPI_DOUBLE, 0, 207, ic, MPI_STATUS_IGNORE);
    }
    from_buf(y_corr);
    MPI_Bcast(stats, 6, MPI_DOUBLE, 0, g_comm);
  }
  void stop()
  {
    if (g_rank == 0) { int32_t cmd = 0; MPI_Send(&cmd, 1, MPI_INT, 0, 200, ic); }
  }
  void destroy() { if (sc) VecScatterDestroy(&sc); if (seq) VecDestroy(&seq); }
};

// --------------------------------------------------- Precomputed H_B loader (HB_MAGIC or PETSc)
Mat load_hb_matrix(const std::string& path, Vec proto, PetscInt L_exp, int m_exp, double dt_exp)
{
  if (!exists(path)) die("missing -ph_hb_file: " + path);
  std::FILE* f = std::fopen(path.c_str(), "rb");
  if (!f) die("cannot open " + path);
  int32_t magic = 0;
  if (std::fread(&magic, sizeof(int32_t), 1, f) != 1) die("empty H_B file: " + path);
  if (magic == 20260502)
  {
    int32_t hdr[7];
    double dt_f = 0.0, cb_chk = 0.0;
    if (std::fread(hdr, sizeof(int32_t), 7, f) != 7 ||
        std::fread(&dt_f, sizeof(double), 1, f) != 1 ||
        std::fread(&cb_chk, sizeof(double), 1, f) != 1)
      die("corrupt HB_MAGIC header in " + path);
    if (hdr[0] != L_exp || hdr[1] != m_exp || std::abs(dt_f - dt_exp) > 1e-11 * dt_exp ||
        hdr[5] != 1 || hdr[6] != L_exp)
      die("HB_MAGIC metadata mismatch in " + path);

    PetscInt r0, r1;
    VecGetOwnershipRange(proto, &r0, &r1);
    const PetscInt m_loc = r1 - r0;
    Mat HB;
    MatCreateDense(g_comm, m_loc, m_loc, L_exp, L_exp, NULL, &HB);
    PetscScalar* arr;
    PetscInt lda = 0;
    MatDenseGetArrayWrite(HB, &arr);
    MatDenseGetLDA(HB, &lda);
    const long off = 8 * (long) sizeof(int32_t) + 2 * (long) sizeof(double)
                     + (long) r0 * (long) L_exp * (long) sizeof(double);
    if (std::fseek(f, off, SEEK_SET) != 0) die("fseek failed on " + path);
    std::vector<double> row((size_t) L_exp);
    for (PetscInt i = 0; i < m_loc; ++i)
    {
      if (std::fread(row.data(), sizeof(double), (size_t) L_exp, f) != (size_t) L_exp)
        die("truncated HB data in " + path);
      for (PetscInt j = 0; j < L_exp; ++j) arr[j * lda + i] = row[(size_t) j];
    }
    MatDenseRestoreArrayWrite(HB, &arr);
    MatAssemblyBegin(HB, MAT_FINAL_ASSEMBLY);
    MatAssemblyEnd(HB, MAT_FINAL_ASSEMBLY);
    std::fclose(f);
    if (g_rank == 0)
      std::cout << "  [H_B] loaded HB_MAGIC dense " << L_exp << " x " << L_exp
                << " (m=" << hdr[1] << ", ngll=" << hdr[2] << ", dt=" << dt_f << ")" << std::endl;
    return HB;
  }
  std::fclose(f);
  PetscViewer viewer;
  PetscViewerBinaryOpen(g_comm, path.c_str(), FILE_MODE_READ, &viewer);
  Mat HB;
  MatCreate(g_comm, &HB);
  MatLoad(HB, viewer);
  PetscViewerDestroy(&viewer);
  return HB;
}

// Compute exact dense H_A^(0) = sclA * C_A * J_A0^{-1} * C_A^T
// Note: here kspA solves J_A0 = (1/(beta dT^2)) M_A + (gamma/(beta dT)) D_A + K_A,
// so sclA = gamma / (beta * dT).
Mat compute_exact_HA0_dense(Mat CA, KSP kspA, double sclA, Vec proto_L)
{
  PetscInt L, nA, r0, r1, m_loc;
  MatGetSize(CA, &L, &nA);
  VecGetOwnershipRange(proto_L, &r0, &r1);
  m_loc = r1 - r0;

  Mat CAT;
  MatTranspose(CA, MAT_INITIAL_MATRIX, &CAT);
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

    PetscInt lda_y = 0;
    const PetscScalar* y_arr;
    MatDenseGetArrayRead(Y_den, &y_arr);
    MatDenseGetLDA(Y_den, &lda_y);
    for (PetscInt c = 0; c < nb; ++c)
      for (PetscInt i = 0; i < m_loc; ++i)
        ha_arr[(j0 + c) * lda_h + i] = y_arr[c * lda_y + i];
    MatDenseRestoreArrayRead(Y_den, &y_arr);

    MatDestroy(&Y_den); MatDestroy(&X_den); MatDestroy(&B_den);
    MatDestroy(&CAT_sub); ISDestroy(&cols_is);
  }
  ISDestroy(&rows_is);
  MatDenseRestoreArrayWrite(HA0, &ha_arr);
  MatAssemblyBegin(HA0, MAT_FINAL_ASSEMBLY);
  MatAssemblyEnd(HA0, MAT_FINAL_ASSEMBLY);
  MatDestroy(&CAT);
  PetscTime(&t1);
  if (g_rank == 0)
    std::cout << "  [P0] assembled exact H_A^(0) (" << L << " x " << L << ") in "
              << (t1 - t0) << " s" << std::endl;
  return HA0;
}

// --------------------------------------------------- Precomputed local HEX27 element data
struct ElemCache
{
  int subdomain = 0;
  bool is_band = false;        // true if any qp has alpha < 0.99 -> ALWAYS strictly elastic!
  int n_nodes = 27;            // 27 for HEX27
  int n_qp = 27;
  std::vector<PetscInt> g_dofs;    // 3 * n_nodes global PETSc DOFs [u0..u26, v0..v26, w0..w26]
  std::vector<int> loc_idx;        // 3 * n_nodes indices into local seq Vec u_loc
  std::vector<double> JxW;         // n_qp
  std::vector<double> alpha;       // n_qp Arlequin weight
  std::vector<double> dphi;        // n_qp * n_nodes * 3: dphi[(q * n_nodes + a) * 3 + d]
  std::vector<std::array<double, 6>> sigma0; // n_qp geostatic stress
  std::vector<carl_nl::GPState> state_n;     // committed state at t_n
  std::vector<carl_nl::GPState> state_tr;    // trial state at current Newton iterate
};

struct NLAssembly
{
  std::vector<ElemCache> elems;
  std::map<int, carl_nl::MatParams> mat_core; // subdomain -> nonlinear params (for alpha >= 0.99)
  std::map<int, carl_nl::MatParams> mat_band; // subdomain -> strictly elastic params
  Vec u_loc = NULL;
  VecScatter sc_u = NULL;

  void build(libMesh::Mesh& mesh,
             carl::weight_parameter_function& wmask,
             const std::string& dofs_A_path,
             const std::map<int, carl_nl::MatParams>& mats_core,
             Vec proto_uA,
             bool geostatic, double K0, double g_acc)
  {
    mat_core = mats_core;
    for (const auto& kv : mats_core)
    {
      auto mel = kv.second;
      mel.model = carl_nl::MatModel::ELASTIC;
      mat_band[kv.first] = mel;
    }

    // Read dofs_A.txt -> map quantized (x, y, z, comp) -> exact global PETSc DOF id
    // (guarantees 100% rank-count-independent alignment with CA, KA, MtA!)
    std::map<std::tuple<int64_t, int64_t, int64_t, int>, PetscInt> dof_lookup;
    {
      std::ifstream f(dofs_A_path);
      if (!f) die("cannot open -nl_dofs_A: " + dofs_A_path);
      std::string line;
      while (std::getline(f, line))
      {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream ss(line);
        long long id; int comp; double x, y, z;
        if (ss >> id >> comp >> x >> y >> z)
        {
          auto k = std::make_tuple((int64_t) std::llround(x * 1e6),
                                   (int64_t) std::llround(y * 1e6),
                                   (int64_t) std::llround(z * 1e6), comp);
          dof_lookup[k] = (PetscInt) id;
        }
      }
    }

    const unsigned int dim = 3;
    libMesh::FEType fe_type(libMesh::SECOND, libMesh::LAGRANGE);
    std::unique_ptr<libMesh::FEBase> fe(libMesh::FEBase::build(dim, fe_type));
    libMesh::QGauss qrule(dim, fe_type.default_quadrature_order());
    fe->attach_quadrature_rule(&qrule);
    const auto& JxW = fe->get_JxW();
    const auto& dphi = fe->get_dphi();
    const auto& qpts = fe->get_xyz();

    std::vector<PetscInt> all_touched;
    long n_band_loc = 0, n_core_soil_loc = 0, n_bldg_loc = 0;

    for (auto el = mesh.active_local_elements_begin(); el != mesh.active_local_elements_end(); ++el)
    {
      const libMesh::Elem* elem = *el;
      fe->reinit(elem);
      ElemCache ec;
      ec.subdomain = (int) elem->subdomain_id();
      if (mat_core.find(ec.subdomain) == mat_core.end())
        die("element subdomain_id " + std::to_string(ec.subdomain) + " missing in physical file");

      const int nn = (int) elem->n_nodes();
      const int nq = (int) qrule.n_points();
      ec.n_nodes = nn;
      ec.n_qp = nq;
      ec.g_dofs.resize((size_t) (3 * nn));
      for (int a = 0; a < nn; ++a)
      {
        const libMesh::Point& pt = elem->point(a);
        const int64_t kx = (int64_t) std::llround(pt(0) * 1e6);
        const int64_t ky = (int64_t) std::llround(pt(1) * 1e6);
        const int64_t kz = (int64_t) std::llround(pt(2) * 1e6);
        for (int c = 0; c < 3; ++c)
        {
          auto it = dof_lookup.find(std::make_tuple(kx, ky, kz, c));
          if (it == dof_lookup.end())
            die("node coord not found in dofs_A.txt!");
          ec.g_dofs[(size_t) (c * nn + a)] = it->second;
          all_touched.push_back(it->second);
        }
      }

      ec.JxW.resize((size_t) nq);
      ec.alpha.resize((size_t) nq);
      ec.dphi.resize((size_t) (nq * nn * 3));
      ec.sigma0.resize((size_t) nq);
      ec.state_n.resize((size_t) nq);
      ec.state_tr.resize((size_t) nq);

      bool band_flag = false;
      const double rho_e = mat_core.at(ec.subdomain).rho;
      for (int q = 0; q < nq; ++q)
      {
        ec.JxW[(size_t) q] = JxW[q];
        const double al = wmask.get_alpha_BIG(qpts[q]);
        ec.alpha[(size_t) q] = al;
        if (al < 0.99) band_flag = true;
        for (int a = 0; a < nn; ++a)
        {
          ec.dphi[(size_t) ((q * nn + a) * 3 + 0)] = dphi[a][q](0);
          ec.dphi[(size_t) ((q * nn + a) * 3 + 1)] = dphi[a][q](1);
          ec.dphi[(size_t) ((q * nn + a) * 3 + 2)] = dphi[a][q](2);
        }
        std::array<double, 6> s0 = {0, 0, 0, 0, 0, 0};
        // Self-equilibrated K0 geostatic stress strictly inside soil core (z < 0, alpha >= 0.99)
        if (geostatic && ec.subdomain == 100 && al >= 0.99 && qpts[q](2) < 0.0)
        {
          const double szz = rho_e * g_acc * qpts[q](2); // negative (compression)
          s0 = {K0 * szz, K0 * szz, szz, 0.0, 0.0, 0.0};
        }
        ec.sigma0[(size_t) q] = s0;
      }
      ec.is_band = band_flag;
      if (ec.is_band) ++n_band_loc;
      else if (ec.subdomain == 100) ++n_core_soil_loc;
      else ++n_bldg_loc;
      elems.push_back(std::move(ec));
    }

    // Build compact local scatter vector u_loc for this rank's touched global DOFs
    std::sort(all_touched.begin(), all_touched.end());
    all_touched.erase(std::unique(all_touched.begin(), all_touched.end()), all_touched.end());
    std::map<PetscInt, int> g2l;
    for (size_t i = 0; i < all_touched.size(); ++i) g2l[all_touched[i]] = (int) i;
    for (auto& ec : elems)
    {
      ec.loc_idx.resize(ec.g_dofs.size());
      for (size_t i = 0; i < ec.g_dofs.size(); ++i) ec.loc_idx[i] = g2l[ec.g_dofs[i]];
    }
    const PetscInt n_u = (PetscInt) all_touched.size();
    VecCreateSeq(PETSC_COMM_SELF, n_u, &u_loc);
    IS is_from, is_to;
    ISCreateGeneral(g_comm, n_u, all_touched.data(), PETSC_COPY_VALUES, &is_from);
    ISCreateStride(PETSC_COMM_SELF, n_u, 0, 1, &is_to);
    VecScatterCreate(proto_uA, is_from, u_loc, is_to, &sc_u);
    ISDestroy(&is_from);
    ISDestroy(&is_to);

    long loc_cnt[3] = {n_core_soil_loc, n_band_loc, n_bldg_loc}, glob_cnt[3] = {0, 0, 0};
    MPI_Allreduce(loc_cnt, glob_cnt, 3, MPI_LONG, MPI_SUM, g_comm);
    if (g_rank == 0)
      std::cout << "  [NL-FEM] cached " << (glob_cnt[0] + glob_cnt[1] + glob_cnt[2])
                << " HEX27 elems (soil_core=" << glob_cnt[0]
                << ", band_elastic=" << glob_cnt[1] << ", building=" << glob_cnt[2]
                << ", geostatic=" << (geostatic ? "ON" : "OFF") << ")" << std::endl;
  }

  struct EvalStats
  {
    long n_yield_soil = 0, n_yield_bldg = 0, n_yield_band = 0;
    double max_epbar_soil = 0.0, max_epbar_bldg = 0.0, band_goct = 0.0;
    double E_el = 0.0, E_hard = 0.0, D_plast = 0.0;
  };

  // Assemble internal force f_int(u) and optionally tangent K_tan(u) (added into K_out)
  EvalStats evaluate(Vec u_glob, Vec f_int, Mat K_out, bool assemble_K, bool force_elastic = false)
  {
    VecScatterBegin(sc_u, u_glob, u_loc, INSERT_VALUES, SCATTER_FORWARD);
    VecScatterEnd(sc_u, u_glob, u_loc, INSERT_VALUES, SCATTER_FORWARD);
    const PetscScalar* ul;
    VecGetArrayRead(u_loc, &ul);

    VecZeroEntries(f_int);
    if (assemble_K && K_out) MatZeroEntries(K_out);

    EvalStats loc;
    std::vector<double> ue, fe;
    std::vector<double> Ke;

    for (auto& ec : elems)
    {
      const int nn = ec.n_nodes;
      const int nd = 3 * nn;
      ue.resize((size_t) nd);
      fe.assign((size_t) nd, 0.0);
      if (assemble_K) Ke.assign((size_t) (nd * nd), 0.0);
      for (int i = 0; i < nd; ++i) ue[(size_t) i] = PetscRealPart(ul[ec.loc_idx[(size_t) i]]);

      const carl_nl::MatParams& mp = (force_elastic || ec.is_band)
                                         ? mat_band.at(ec.subdomain)
                                         : mat_core.at(ec.subdomain);

      for (int q = 0; q < ec.n_qp; ++q)
      {
        const double wq = ec.alpha[(size_t) q] * ec.JxW[(size_t) q];
        const double* dp = &ec.dphi[(size_t) (q * nn * 3)];

        // Compute displacement gradient -> engineering strain Voigt [exx, eyy, ezz, 2exy, 2eyz, 2exz]
        double g[3][3] = {};
        for (int a = 0; a < nn; ++a)
        {
          const double ux = ue[(size_t) a], uy = ue[(size_t) (nn + a)], uz = ue[(size_t) (2 * nn + a)];
          const double dpx = dp[3 * a + 0], dpy = dp[3 * a + 1], dpz = dp[3 * a + 2];
          g[0][0] += ux * dpx; g[0][1] += ux * dpy; g[0][2] += ux * dpz;
          g[1][0] += uy * dpx; g[1][1] += uy * dpy; g[1][2] += uy * dpz;
          g[2][0] += uz * dpx; g[2][1] += uz * dpy; g[2][2] += uz * dpz;
        }
        const double eps[6] = {
          g[0][0], g[1][1], g[2][2],
          g[0][1] + g[1][0], g[1][2] + g[2][1], g[0][2] + g[2][0]
        };

        if (ec.is_band)
        {
          const double exx = eps[0], eyy = eps[1], ezz = eps[2];
          const double exy = 0.5 * eps[3], eyz = 0.5 * eps[4], exz = 0.5 * eps[5];
          const double goct = (2.0 / 3.0) * std::sqrt(
              (exx - eyy) * (exx - eyy) + (eyy - ezz) * (eyy - ezz) + (ezz - exx) * (ezz - exx)
              + 6.0 * (exy * exy + eyz * eyz + exz * exz));
          if (goct > loc.band_goct) loc.band_goct = goct;
        }

        carl_nl::MatEval ev;
        carl_nl::evaluate_constitutive(mp, eps, ec.sigma0[(size_t) q].data(), ec.state_n[(size_t) q], ev);
        ec.state_tr[(size_t) q] = ev.trial_state;

        // Dynamic stress increment dsigma = sigma - sigma0 (exact zero residual at u = 0, cancellation-free!)
        const double* s_dyn = ev.dsigma;

        // Internal force f_e += wq * B^T * s_dyn
        for (int a = 0; a < nn; ++a)
        {
          const double dx = dp[3 * a + 0], dy = dp[3 * a + 1], dz = dp[3 * a + 2];
          fe[(size_t) a]          += wq * (dx * s_dyn[0] + dy * s_dyn[3] + dz * s_dyn[5]);
          fe[(size_t) (nn + a)]   += wq * (dy * s_dyn[1] + dx * s_dyn[3] + dz * s_dyn[4]);
          fe[(size_t) (2*nn + a)] += wq * (dz * s_dyn[2] + dy * s_dyn[4] + dx * s_dyn[5]);
        }

        // Consistent tangent Ke += wq * B^T * C_alg * B
        if (assemble_K)
        {
          // Precompute CB[6][3] for node b: row m of C * B_b
          for (int a = 0; a < nn; ++a)
          {
            const double ax = dp[3 * a + 0], ay = dp[3 * a + 1], az = dp[3 * a + 2];
            // BtC[3][6] = B_a^T * C_alg
            double BtC[3][6];
            for (int k = 0; k < 6; ++k)
            {
              BtC[0][k] = ax * ev.C[0][k] + ay * ev.C[3][k] + az * ev.C[5][k];
              BtC[1][k] = ay * ev.C[1][k] + ax * ev.C[3][k] + az * ev.C[4][k];
              BtC[2][k] = az * ev.C[2][k] + ay * ev.C[4][k] + ax * ev.C[5][k];
            }
            for (int b = 0; b < nn; ++b)
            {
              const double bx = dp[3 * b + 0], by = dp[3 * b + 1], bz = dp[3 * b + 2];
              const int ra[3] = {a, nn + a, 2 * nn + a};
              const int cb[3] = {b, nn + b, 2 * nn + b};
              for (int ic = 0; ic < 3; ++ic)
              {
                Ke[(size_t) (ra[ic] * nd + cb[0])] += wq * (BtC[ic][0] * bx + BtC[ic][3] * by + BtC[ic][5] * bz);
                Ke[(size_t) (ra[ic] * nd + cb[1])] += wq * (BtC[ic][1] * by + BtC[ic][3] * bx + BtC[ic][4] * bz);
                Ke[(size_t) (ra[ic] * nd + cb[2])] += wq * (BtC[ic][2] * bz + BtC[ic][4] * by + BtC[ic][5] * bx);
              }
            }
          }
        }

        loc.E_el += wq * ev.psi_el;
        loc.E_hard += wq * ev.psi_hard;
        loc.D_plast += wq * ev.trial_state.diss;
        if (ev.yielded)
        {
          if (ec.is_band) ++loc.n_yield_band;
          else if (ec.subdomain == 100) ++loc.n_yield_soil;
          else ++loc.n_yield_bldg;
        }
        if (!ec.is_band)
        {
          if (ec.subdomain == 100) loc.max_epbar_soil = std::max(loc.max_epbar_soil, ev.trial_state.epbar);
          else                     loc.max_epbar_bldg = std::max(loc.max_epbar_bldg, ev.trial_state.epbar);
        }
      }

      VecSetValues(f_int, nd, ec.g_dofs.data(), fe.data(), ADD_VALUES);
      if (assemble_K && K_out)
        MatSetValues(K_out, nd, ec.g_dofs.data(), nd, ec.g_dofs.data(), Ke.data(), ADD_VALUES);
    }

    VecRestoreArrayRead(u_loc, &ul);
    VecAssemblyBegin(f_int); VecAssemblyEnd(f_int);
    if (assemble_K && K_out) { MatAssemblyBegin(K_out, MAT_FINAL_ASSEMBLY); MatAssemblyEnd(K_out, MAT_FINAL_ASSEMBLY); }

    EvalStats glob;
    long lcnt[3] = {loc.n_yield_soil, loc.n_yield_bldg, loc.n_yield_band}, gcnt[3];
    MPI_Allreduce(lcnt, gcnt, 3, MPI_LONG, MPI_SUM, g_comm);
    glob.n_yield_soil = gcnt[0]; glob.n_yield_bldg = gcnt[1]; glob.n_yield_band = gcnt[2];
    double lmax[3] = {loc.max_epbar_soil, loc.max_epbar_bldg, loc.band_goct}, gmax[3];
    MPI_Allreduce(lmax, gmax, 3, MPI_DOUBLE, MPI_MAX, g_comm);
    glob.max_epbar_soil = gmax[0]; glob.max_epbar_bldg = gmax[1]; glob.band_goct = gmax[2];
    double lsum[3] = {loc.E_el, loc.E_hard, loc.D_plast}, gsum[3];
    MPI_Allreduce(lsum, gsum, 3, MPI_DOUBLE, MPI_SUM, g_comm);
    glob.E_el = gsum[0]; glob.E_hard = gsum[1]; glob.D_plast = gsum[2];
    return glob;
  }

  void commit()
  {
    for (auto& ec : elems) ec.state_n = ec.state_tr;
  }

  void destroy()
  {
    if (sc_u) VecScatterDestroy(&sc_u);
    if (u_loc) VecDestroy(&u_loc);
  }
};

// --------------------------------------------------- Schur operator & ScaLAPACK P0 PC
struct SchurCtx
{
  Mat CA = NULL;
  Mat HB = NULL;
  KSP kspA = NULL;
  double sclA = 0.0; // gamma / (beta * dT)
  Vec tA = NULL, sA = NULL, yB = NULL;
};

PetscErrorCode Schur_mult(Mat H, Vec p, Vec y)
{
  SchurCtx* c;
  MatShellGetContext(H, &c);
  MatMultTranspose(c->CA, p, c->tA);
  KSPSolve(c->kspA, c->tA, c->sA);
  MatMult(c->CA, c->sA, y);
  VecScale(y, c->sclA);
  MatMult(c->HB, p, c->yB);
  VecAXPY(y, 1.0, c->yB);
  return 0;
}

struct ScaPC
{
  Mat P = NULL;
  KSP kspP = NULL;
  Vec sx = NULL, sy = NULL;
  VecScatter sc_to = NULL, sc_from = NULL;
};

PetscErrorCode ScaPC_apply(PC pc, Vec x, Vec y)
{
  ScaPC* c;
  PCShellGetContext(pc, &c);
  VecScatterBegin(c->sc_to, x, c->sx, INSERT_VALUES, SCATTER_FORWARD);
  VecScatterEnd(c->sc_to, x, c->sx, INSERT_VALUES, SCATTER_FORWARD);
  KSPSolve(c->kspP, c->sx, c->sy);
  VecScatterBegin(c->sc_from, c->sy, y, INSERT_VALUES, SCATTER_FORWARD);
  VecScatterEnd(c->sc_from, c->sy, y, INSERT_VALUES, SCATTER_FORWARD);
  return 0;
}

carl_nl::MatModel parse_model(const std::string& s)
{
  if (s == "elastic") return carl_nl::MatModel::ELASTIC;
  if (s == "j2")      return carl_nl::MatModel::J2_KINISO;
  if (s == "dp")      return carl_nl::MatModel::DRUCKER_PRAGER;
  die("unknown material model '" + s + "' (use elastic, j2, or dp)");
  return carl_nl::MatModel::ELASTIC;
}
} // namespace

// ===========================================================================
int run_nl(int argc, char** argv, MPI_Comm carl_comm, MPI_Comm inter_comm)
{
  libMesh::LibMeshInit init(argc, argv, carl_comm);
  libMesh::Parallel::Communicator& WorldComm = init.comm();
  g_comm = WorldComm.get();
  g_rank = WorldComm.rank();

  GetPot cl(argc, argv);
  GetPot fp_deck;
  std::string deck, outdir = "work_nl";
  if (!cl.search(2, "--inputfile", "-i")) die("usage: -i <dyn deck> -o <out dir> ...");
  deck = cl.next(deck);
  fp_deck.parse_input_file(deck, "#", "\n", " \t\n");
  if (cl.search(2, "--output", "-o")) outdir = cl.next(outdir);

  carl::feti_loop_dyn_params ip;
  get_input_params(fp_deck, ip);
  const carl::NewmarkParams nmA = ip.newmark_A, nmB = ip.newmark_B;
  const int m = ip.inner_loop_times;
  if (nmA.beta <= 0.0) die("CArl_PH_nonlinear_ssi requires implicit Newmark on A (beta_A > 0)");

  // CLI options
  PetscInt nsteps = ip.outer_loop_times, max_nl_it = 12, out_every = 10;
  PetscReal nl_rtol = 1e-10, cg_rtol = 1e-11, band_lim = 0.0;
  PetscBool geostatic = PETSC_FALSE;
  PetscReal K0 = 0.5, g_acc = 9.81;
  char mesh_path[PETSC_MAX_PATH_LEN] = "", phys_path[PETSC_MAX_PATH_LEN] = "";
  char mask_path[PETSC_MAX_PATH_LEN] = "", mask_idx_path[PETSC_MAX_PATH_LEN] = "";
  char dofs_A_path[PETSC_MAX_PATH_LEN] = "", hb_path[PETSC_MAX_PATH_LEN] = "";
  char soil_mod_s[32] = "elastic", bldg_mod_s[32] = "elastic";
  PetscReal soil_sy = 1e30, soil_c = 1e30, soil_phi = 0.0, soil_Hiso = 0.0, soil_Hkin = 0.0;
  PetscReal bldg_sy = 1e30, bldg_Hiso = 0.0, bldg_Hkin = 0.0;

  PetscOptionsGetInt(NULL, NULL, "-ph_steps", &nsteps, NULL);
  PetscOptionsGetInt(NULL, NULL, "-nl_max_it", &max_nl_it, NULL);
  PetscOptionsGetInt(NULL, NULL, "-nl_out_every", &out_every, NULL);
  PetscOptionsGetReal(NULL, NULL, "-nl_rtol", &nl_rtol, NULL);
  PetscOptionsGetReal(NULL, NULL, "-nl_cg_rtol", &cg_rtol, NULL);
  PetscOptionsGetReal(NULL, NULL, "-nl_band_strain_limit", &band_lim, NULL);
  PetscOptionsGetBool(NULL, NULL, "-nl_geostatic", &geostatic, NULL);
  PetscOptionsGetReal(NULL, NULL, "-nl_K0", &K0, NULL);
  PetscOptionsGetReal(NULL, NULL, "-nl_g", &g_acc, NULL);
  PetscOptionsGetString(NULL, NULL, "-nl_mesh", mesh_path, sizeof(mesh_path), NULL);
  PetscOptionsGetString(NULL, NULL, "-nl_phys", phys_path, sizeof(phys_path), NULL);
  PetscOptionsGetString(NULL, NULL, "-nl_mask", mask_path, sizeof(mask_path), NULL);
  PetscOptionsGetString(NULL, NULL, "-nl_mask_idx", mask_idx_path, sizeof(mask_idx_path), NULL);
  PetscOptionsGetString(NULL, NULL, "-nl_dofs_A", dofs_A_path, sizeof(dofs_A_path), NULL);
  PetscOptionsGetString(NULL, NULL, "-ph_hb_file", hb_path, sizeof(hb_path), NULL);
  PetscOptionsGetString(NULL, NULL, "-nl_soil_model", soil_mod_s, sizeof(soil_mod_s), NULL);
  PetscOptionsGetString(NULL, NULL, "-nl_bldg_model", bldg_mod_s, sizeof(bldg_mod_s), NULL);
  PetscOptionsGetReal(NULL, NULL, "-nl_soil_sy", &soil_sy, NULL);
  PetscOptionsGetReal(NULL, NULL, "-nl_soil_c", &soil_c, NULL);
  PetscOptionsGetReal(NULL, NULL, "-nl_soil_phi", &soil_phi, NULL);
  PetscOptionsGetReal(NULL, NULL, "-nl_soil_Hiso", &soil_Hiso, NULL);
  PetscOptionsGetReal(NULL, NULL, "-nl_soil_Hkin", &soil_Hkin, NULL);
  PetscOptionsGetReal(NULL, NULL, "-nl_bldg_sy", &bldg_sy, NULL);
  PetscOptionsGetReal(NULL, NULL, "-nl_bldg_Hiso", &bldg_Hiso, NULL);
  PetscOptionsGetReal(NULL, NULL, "-nl_bldg_Hkin", &bldg_Hkin, NULL);

  if (g_rank == 0)
  {
    std::cout << "\n[PH-NL] Track I Phase 3: Nonlinear libMesh Model A <-> Linear SEM3D Model B (Newton-Schur)\n"
              << "  m = " << m << ", dT_A = " << nmA.deltat << " (beta=" << nmA.beta << ", gamma=" << nmA.gamma
              << "), dt_B = " << nmB.deltat << ", steps = " << nsteps << "\n"
              << "  soil(100): " << soil_mod_s << " (sy=" << soil_sy << ", c=" << soil_c
              << ", phi=" << soil_phi << " deg, Hiso=" << soil_Hiso << ", Hkin=" << soil_Hkin
              << ", geostatic=" << (geostatic ? "ON" : "OFF") << ")\n"
              << "  bldg(101): " << bldg_mod_s << " (sy=" << bldg_sy << ", Hiso=" << bldg_Hiso
              << ", Hkin=" << bldg_Hkin << ")\n"
              << "  out = " << outdir << std::endl;
    if (!mkdir_p(outdir + "/results")) die("cannot create " + outdir + "/results");
  }
  MPI_Barrier(g_comm);

  // 1. Built-in FD tangent verification before touching any physics
  carl_nl::verify_material_tangents(g_rank);

  // 2. Load constant PETSc operators (CA, KA, MtA, optional DA) -> extract exact MA
  Mat MtA = load_mat(ip.matrix_A.mass_tilde);
  Mat KA  = load_mat(ip.matrix_A.stiffness);
  Mat CA  = load_mat(ip.matrix_A.coupling);
  Mat DA  = NULL;
  auto nonzero = [](Mat M) { PetscReal n; MatNorm(M, NORM_FROBENIUS, &n); return n > 0; };
  if (!ip.matrix_A.damping.empty() && exists(ip.matrix_A.damping))
  { DA = load_mat(ip.matrix_A.damping); if (!nonzero(DA)) MatDestroy(&DA); }

  const double dT = nmA.deltat;
  const double bdt2 = nmA.beta * dT * dT;
  const double gdt  = nmA.gamma * dT;
  const double cM = 1.0 / bdt2;       // coeff of M_A in J_A
  const double cD = nmA.gamma / (nmA.beta * dT); // coeff of D_A in J_A AND of C_A in Schur!

  // MA = MtA - beta*dT^2*KA - gamma*dT*DA
  Mat MA;
  MatDuplicate(MtA, MAT_COPY_VALUES, &MA);
  MatAXPY(MA, -bdt2, KA, SAME_NONZERO_PATTERN);
  if (DA) MatAXPY(MA, -gdt, DA, SAME_NONZERO_PATTERN);

  // Dynamic mass+damping baseline MD_base = (1/(beta dT^2)) MA + (gamma/(beta dT)) DA
  Mat MD_base;
  MatDuplicate(MA, MAT_COPY_VALUES, &MD_base);
  MatScale(MD_base, cM);
  if (DA) MatAXPY(MD_base, cD, DA, SAME_NONZERO_PATTERN);

  // Elastic initial dynamic tangent J_A0 = MD_base + KA  (== (1/(beta dT^2)) MtA)
  Mat JA0;
  MatDuplicate(MtA, MAT_COPY_VALUES, &JA0);
  MatScale(JA0, cM);

  // Dynamic working tangent matrix J_cur (SAME_NONZERO_PATTERN as JA0 / MtA!)
  Mat J_cur, K_tan;
  MatDuplicate(JA0, MAT_DO_NOT_COPY_VALUES, &J_cur);
  MatDuplicate(JA0, MAT_DO_NOT_COPY_VALUES, &K_tan);
  MatSetOption(K_tan, MAT_NEW_NONZERO_LOCATIONS, PETSC_FALSE);

  // Optional modal external force on A
  carl::dyn_force_params fp;
  {
    GetPot fparser;
    fparser.parse_input_file(ip.force_prepare_params, "#", "\n", " \t\n");
    carl::get_input_params(fparser, ip.force_prepare_method, fp);
  }
  Vec modalA = load_vec(fp.modal_A);
  Series serA;
  serA.read(fp.time_series_A);

  // 3. Build libMesh HEX27 mesh + physical properties + Arlequin mask + precomputed element cache
  libMesh::Mesh mesh(WorldComm, 3);
  mesh.read(std::string(mesh_path));
  mesh.prepare_for_use();
  mesh.all_second_order(true);

  libMesh::Mesh mesh_w(WorldComm, 3);
  mesh_w.allow_renumbering(false);
  mesh_w.read(std::string(mask_path));
  mesh_w.prepare_for_use();
  carl::weight_parameter_function wmask(mesh_w);
  {
    GetPot wp;
    wp.parse_input_file(std::string(mask_idx_path), "#", "\n", " \t\n");
    const int idx_mac = wp("MacroDomainOnlyIdx", 69);
    const int idx_mic = wp("MicroDomainOnlyIdx", 67);
    const int idx_cpl = wp("CouplingDomainIdx", 68);
    const double al_mac = wp("AlphaCouplingMacro", 0.5);
    const double al_eps = wp("AlphaEps", 0.99);
    wmask.set_parameters(al_eps, al_mac, idx_mac, idx_mic, idx_cpl);
  }

  std::map<int, carl_nl::MatParams> mats_core;
  {
    std::ifstream pf(phys_path);
    if (!pf) die("cannot open -nl_phys: " + std::string(phys_path));
    int nsub = 0; pf >> nsub;
    for (int i = 0; i < nsub; ++i)
    {
      double E, mu, rho; int tag;
      pf >> E >> mu >> rho >> tag;
      carl_nl::MatParams mp;
      mp.E = E; mp.mu = mu; mp.rho = rho;
      if (tag == 100)
      {
        mp.model = parse_model(soil_mod_s);
        mp.sigma_y = soil_sy; mp.cohesion = soil_c; mp.phi_deg = soil_phi;
        mp.H_iso = soil_Hiso; mp.H_kin = soil_Hkin;
      }
      else
      {
        mp.model = parse_model(bldg_mod_s);
        mp.sigma_y = bldg_sy; mp.H_iso = bldg_Hiso; mp.H_kin = bldg_Hkin;
      }
      mp.finalize_elastic();
      mats_core[tag] = mp;
    }
  }

  Vec uA, vA, aA, uAp, vAp, f_int, f_ext, R_A, du_free, du_corr, tmpA;
  MatCreateVecs(MtA, &uA, NULL);
  for (Vec* w : {&vA, &aA, &uAp, &vAp, &f_int, &f_ext, &R_A, &du_free, &du_corr, &tmpA}) VecDuplicate(uA, w);
  for (Vec w : {uA, vA, aA}) VecZeroEntries(w);

  NLAssembly nla;
  nla.build(mesh, wmask, std::string(dofs_A_path), mats_core, uA, geostatic == PETSC_TRUE, K0, g_acc);

  // Mandatory startup verification: libMesh elastic K_tan & f_int vs loaded KA!
  {
    Vec xchk, y_ka, y_nl, y_kt;
    VecDuplicate(uA, &xchk); VecDuplicate(uA, &y_ka); VecDuplicate(uA, &y_nl); VecDuplicate(uA, &y_kt);
    PetscRandom rnd;
    PetscRandomCreate(g_comm, &rnd);
    PetscRandomSetSeed(rnd, 20261210);
    PetscRandomSeed(rnd);
    VecSetRandom(xchk, rnd);
    VecScale(xchk, 1e-6);
    PetscRandomDestroy(&rnd);

    nla.evaluate(xchk, y_nl, K_tan, true, true);
    MatMult(KA, xchk, y_ka);
    MatMult(K_tan, xchk, y_kt);
    const double e_f = rel(y_nl, y_ka);
    const double e_k = rel(y_kt, y_ka);
    if (g_rank == 0)
      std::cout << "  check libMesh NL-FEM vs loaded KA: ||f_el(x) - K_A x||/||K_A x|| = " << e_f
                << ", ||K_el x - K_A x||/||K_A x|| = " << e_k << std::endl;
    if (e_f > 1e-11 || e_k > 1e-11) die("libMesh NL-FEM does not match loaded KA!");
    VecDestroy(&xchk); VecDestroy(&y_ka); VecDestroy(&y_nl); VecDestroy(&y_kt);
  }

  // 4. Factor elastic J_A0 (MUMPS Cholesky) & prepare working nonlinear kspA_nl (MUMPS Cholesky)
  auto make_mumps_ksp = [&](const char* prefix, Mat M) {
    KSP k;
    KSPCreate(g_comm, &k);
    KSPSetOptionsPrefix(k, prefix);
    KSPSetOperators(k, M, M);
    KSPSetType(k, KSPPREONLY);
    PC pc; KSPGetPC(k, &pc);
    PCSetType(pc, PCCHOLESKY);
    PCFactorSetMatSolverType(pc, MATSOLVERMUMPS);
    KSPSetFromOptions(k);
    KSPSetUp(k);
    return k;
  };
  KSP kspA0 = make_mumps_ksp("a0_", JA0);
  MatCopy(JA0, J_cur, SAME_NONZERO_PATTERN);
  KSP kspA_nl = make_mumps_ksp("anl_", J_cur);

  // 5. SEM3D handshake + precomputed H_B + live-APPLY check + exact ScaLAPACK P0
  PetscInt L, nA;
  MatGetSize(CA, &L, &nA);
  Vec lam, lam_prev, dlam, vB_free, R_lam, r_lam, cav, gapv;
  MatCreateVecs(CA, NULL, &lam);
  for (Vec* w : {&lam_prev, &dlam, &vB_free, &R_lam, &r_lam, &cav, &gapv}) VecDuplicate(lam, w);
  VecZeroEntries(lam); VecZeroEntries(lam_prev);

  Sem3DB semB;
  semB.setup(inter_comm, lam);
  semB.handshake(nmB.deltat, m);

  Mat HB = load_hb_matrix(std::string(hb_path), lam, L, m, nmB.deltat);
  {
    Vec pchk, y_pre, y_live;
    VecDuplicate(lam, &pchk); VecDuplicate(lam, &y_pre); VecDuplicate(lam, &y_live);
    PetscRandom rnd;
    PetscRandomCreate(g_comm, &rnd);
    PetscRandomSetSeed(rnd, 20261207);
    PetscRandomSeed(rnd);
    for (int iv = 0; iv < 2; ++iv)
    {
      VecSetRandom(pchk, rnd);
      MatMult(HB, pchk, y_pre);
      semB.apply(pchk, y_live);
      const double err = rel(y_pre, y_live);
      if (g_rank == 0)
        std::cout << "  check precomputed H_B vec " << (iv + 1) << ": " << err << std::endl;
      if (err > 1e-11) die("precomputed H_B failed live-APPLY check!");
    }
    PetscRandomDestroy(&rnd);
    VecDestroy(&pchk); VecDestroy(&y_pre); VecDestroy(&y_live);
  }

  // Exact fixed preconditioner P0 = H_A^(0) + H_B factored via ScaLAPACK
  ScaPC spc;
  {
    Mat HA0 = compute_exact_HA0_dense(CA, kspA0, cD, lam);
    MatAXPY(HA0, 1.0, HB, SAME_NONZERO_PATTERN);
    Mat P0T, P0d;
    MatTranspose(HA0, MAT_INITIAL_MATRIX, &P0T);
    MatDuplicate(HA0, MAT_COPY_VALUES, &P0d);
    MatAXPY(P0d, -1.0, P0T, SAME_NONZERO_PATTERN);
    PetscReal nP, nD;
    MatNorm(HA0, NORM_FROBENIUS, &nP);
    MatNorm(P0d, NORM_FROBENIUS, &nD);
    const double asym = nD / std::max((double) nP, 1e-300);
    if (g_rank == 0) std::cout << "  [P0] ||P0 - P0^T||_F / ||P0||_F = " << asym << std::endl;
    if (asym > 1e-11) die("P0 symmetry check failed!");
    MatAXPY(HA0, 1.0, P0T, SAME_NONZERO_PATTERN);
    MatScale(HA0, 0.5);
    MatDestroy(&P0T); MatDestroy(&P0d);

    PetscLogDouble tf0, tf1;
    PetscTime(&tf0);
    MatConvert(HA0, MATSCALAPACK, MAT_INITIAL_MATRIX, &spc.P);
    MatDestroy(&HA0);
    KSPCreate(g_comm, &spc.kspP);
    KSPSetOperators(spc.kspP, spc.P, spc.P);
    KSPSetType(spc.kspP, KSPPREONLY);
    PC pc; KSPGetPC(spc.kspP, &pc);
    PCSetType(pc, PCCHOLESKY);
    PCFactorSetMatSolverType(pc, MATSOLVERSCALAPACK);
    KSPSetUp(spc.kspP);
    PetscTime(&tf1);
    MatCreateVecs(spc.P, &spc.sy, &spc.sx);
    PetscInt p0, p1, q0, q1; IS isp, isq;
    VecGetOwnershipRange(lam, &p0, &p1); ISCreateStride(g_comm, p1 - p0, p0, 1, &isp);
    VecScatterCreate(lam, isp, spc.sx, isp, &spc.sc_to); ISDestroy(&isp);
    VecGetOwnershipRange(spc.sy, &q0, &q1); ISCreateStride(g_comm, q1 - q0, q0, 1, &isq);
    VecScatterCreate(spc.sy, isq, lam, isq, &spc.sc_from); ISDestroy(&isq);
    if (g_rank == 0)
      std::cout << "  [P0] ScaLAPACK Cholesky factored " << L << " x " << L
                << " in " << (tf1 - tf0) << " s" << std::endl;
  }

  // Schur KSP (matrix-free CG preconditioned by fixed exact P0!)
  SchurCtx sctx;
  sctx.CA = CA; sctx.HB = HB; sctx.kspA = kspA0; sctx.sclA = cD;
  VecDuplicate(uA, &sctx.tA); VecDuplicate(uA, &sctx.sA); VecDuplicate(lam, &sctx.yB);
  Mat H_schur;
  {
    PetscInt lm; VecGetLocalSize(lam, &lm);
    MatCreateShell(g_comm, lm, lm, L, L, &sctx, &H_schur);
    MatShellSetOperation(H_schur, MATOP_MULT, (void (*)(void)) Schur_mult);
  }
  KSP kspH;
  KSPCreate(g_comm, &kspH);
  KSPSetOperators(kspH, H_schur, H_schur);
  KSPSetType(kspH, KSPCG);
  KSPSetTolerances(kspH, cg_rtol, 1e-30, PETSC_DEFAULT, 200);
  {
    PC pc; KSPGetPC(kspH, &pc);
    PCSetType(pc, PCSHELL);
    PCShellSetContext(pc, &spc);
    PCShellSetApply(pc, ScaPC_apply);
  }
  KSPSetUp(kspH);

  std::ofstream fnl, fsem, fgap;
  if (g_rank == 0)
  {
    fnl.open(outdir + "/nl_stats.dat");
    fnl.precision(10);
    fnl << "# step t nl_its cg_its y_soil y_bldg y_band epbar_soil epbar_bldg band_goct_A E_kin_A E_el_A E_hard_A D_plast_A wall_s" << std::endl;
    fsem.open(outdir + "/sem3d_B_stats.dat");
    fsem.precision(15);
    fsem << "# step t E_B_kin E_B_pot E_B bandB_vx max_uB max_vB" << std::endl;
    fsem << "0 0 0 0 0 0 0 0" << std::endl;
    fgap.open(outdir + "/ph_gap.dat");
    fgap.precision(10);
  }
  write_vec(uA, outdir + "/results/disp_A_0.petscvec");
  write_vec(vA, outdir + "/results/speed_A_0.petscvec");

  long tot_nl_its = 0, tot_cg_its = 0, tot_refactors = 0;
  PetscLogDouble t_loop0;
  PetscTime(&t_loop0);

  for (int n = 0; n < nsteps; ++n)
  {
    PetscLogDouble ts;
    PetscTime(&ts);
    const double t_next = (n + 1) * dT;

    // 1. Launch SEM3D FREE step concurrently!
    semB.free_start(n);

    // 2. Newmark predictors for Model A
    VecCopy(uA, uAp); VecAXPY(uAp, dT, vA); VecAXPY(uAp, (0.5 - nmA.beta) * dT * dT, aA);
    VecCopy(vA, vAp); VecAXPY(vAp, (1.0 - nmA.gamma) * dT, aA);

    // External load f_ext(t_{n+1})
    VecCopy(modalA, f_ext);
    VecScale(f_ext, serA.at(t_next));

    // Initial guess: u = u_pred, lam = 0 (matches linear Time-PH on iter 0!)
    VecCopy(uAp, uA);
    VecZeroEntries(lam);

    // Wait for SEM3D FREE velocity C_B v_B^free
    semB.free_wait(vB_free);

    // 3. Coupled Newton-Schur loop for (uA, lam)
    int nl_it = 0;
    long step_cg = 0;
    NLAssembly::EvalStats est;
    double norm_RA0 = 0.0, norm_Rl0 = 0.0;
    double norm_RA = 0.0, norm_Rl = 0.0;
    bool converged = false;

    for (nl_it = 0; nl_it < max_nl_it; ++nl_it)
    {
      // Kinematics at current uA
      VecWAXPY(aA, -1.0, uAp, uA); VecScale(aA, cM);
      VecWAXPY(vA, gdt, aA, vAp);

      // Evaluate f_int(uA) + K_tan(uA)
      est = nla.evaluate(uA, f_int, K_tan, true, false);
      const bool any_yield = (est.n_yield_soil + est.n_yield_bldg + est.n_yield_band) > 0;

      // R_A = M_A aA + D_A vA + f_int - f_ext + C_A^T lam
      MatMult(MA, aA, R_A);
      if (DA) { MatMult(DA, vA, tmpA); VecAXPY(R_A, 1.0, tmpA); }
      VecAXPY(R_A, 1.0, f_int);
      VecAXPY(R_A, -1.0, f_ext);
      MatMultTranspose(CA, lam, tmpA);
      VecAXPY(R_A, 1.0, tmpA);

      // R_lam = C_A vA - C_B v_B^free - H_B lam
      MatMult(CA, vA, R_lam);
      VecAXPY(R_lam, -1.0, vB_free);
      MatMult(HB, lam, gapv);
      VecAXPY(R_lam, -1.0, gapv);

      PetscReal rA_nrm, rL_nrm, cav_nrm;
      VecNorm(R_A, NORM_2, &rA_nrm);
      VecNorm(R_lam, NORM_2, &rL_nrm);
      MatMult(CA, vA, cav);
      VecNorm(cav, NORM_2, &cav_nrm);
      norm_RA = rA_nrm; norm_Rl = rL_nrm;
      if (nl_it == 0) { norm_RA0 = std::max((double) rA_nrm, 1e-30); norm_Rl0 = std::max((double) rL_nrm, 1e-30); }

      const double rel_A = norm_RA / norm_RA0;
      const double rel_L = norm_Rl / std::max((double) cav_nrm, norm_Rl0);
      if (nl_it > 0 && (rel_A <= nl_rtol || norm_RA <= 1e-12) && (rel_L <= nl_rtol || norm_Rl <= 1e-12))
      {
        converged = true;
        break;
      }

      // Select tangent solver: zero refactor when strictly elastic!
      if (!any_yield)
      {
        sctx.kspA = kspA0;
      }
      else
      {
        MatCopy(MD_base, J_cur, SAME_NONZERO_PATTERN);
        MatAXPY(J_cur, 1.0, K_tan, SAME_NONZERO_PATTERN);
        KSPSetOperators(kspA_nl, J_cur, J_cur);
        KSPSetUp(kspA_nl);
        sctx.kspA = kspA_nl;
        ++tot_refactors;
      }

      // Free Newton step: J_A * du_free = -R_A
      VecScale(R_A, -1.0);
      KSPSolve(sctx.kspA, R_A, du_free);

      // Interface Schur RHS: r_lam = R_lam + cD * C_A * du_free
      MatMult(CA, du_free, r_lam);
      VecAYPX(r_lam, cD, R_lam);

      // Solve H^(k) dlam = r_lam via P0-preconditioned CG
      PetscReal nr;
      VecNorm(r_lam, NORM_2, &nr);
      PetscInt cg_its = 0;
      VecZeroEntries(dlam);
      if (nr > 0.0)
      {
        // Tight CG tol on final Newton polish; slightly relaxed on early nonlinear iters
        const double etol = (any_yield && nl_it == 0) ? std::max((double) cg_rtol, 1e-7) : (double) cg_rtol;
        KSPSetTolerances(kspH, etol, 1e-30, PETSC_DEFAULT, 200);
        KSPSolve(kspH, r_lam, dlam);
        KSPGetIterationNumber(kspH, &cg_its);
      }
      step_cg += cg_its;

      // Back-substitute: du = du_free - J_A^{-1} C_A^T dlam
      MatMultTranspose(CA, dlam, tmpA);
      KSPSolve(sctx.kspA, tmpA, du_corr);
      VecAXPY(uA, 1.0, du_free);
      VecAXPY(uA, -1.0, du_corr);
      VecAXPY(lam, 1.0, dlam);
    }
    if (!converged)
    {
      // Final residual evaluation after max_nl_it
      VecWAXPY(aA, -1.0, uAp, uA); VecScale(aA, cM);
      VecWAXPY(vA, gdt, aA, vAp);
      est = nla.evaluate(uA, f_int, NULL, false, false);
      if (g_rank == 0)
        std::cerr << "[PH-NL] WARNING step " << (n + 1) << " did not converge in " << max_nl_it
                  << " its (rel_A=" << norm_RA / norm_RA0 << ", rL=" << norm_Rl << ")" << std::endl;
    }

    // Hard Arlequin band linearity guard
    if (band_lim > 0.0 && est.band_goct > band_lim)
      die("Arlequin band strain " + std::to_string(est.band_goct) + " exceeded limit " + std::to_string(band_lim));

    // Commit plastic state at t_{n+1}
    nla.commit();
    tot_nl_its += nl_it;
    tot_cg_its += step_cg;

    // 4. Correct SEM3D B with converged lam (returns live C_B v_B in gapv!)
    double bstats[6] = {};
    semB.correct(lam, gapv, bstats);

    // Kinetic energy of A: 0.5 * vA^T M_A vA
    MatMult(MA, vA, tmpA);
    PetscScalar vk;
    VecDot(vA, tmpA, &vk);
    const double E_kin_A = 0.5 * PetscRealPart(vk);

    // Final LIVE interface velocity gap check: ||C_A v_A - C_B v_B_live|| / ||C_A v_A||
    MatMult(CA, vA, cav);
    VecAYPX(gapv, -1.0, cav);
    PetscReal ngap, ncav;
    VecNorm(gapv, NORM_2, &ngap);
    VecNorm(cav, NORM_2, &ncav);

    PetscLogDouble te;
    PetscTime(&te);
    const double w_s = te - ts;

    if (g_rank == 0)
    {
      fnl << (n + 1) << " " << t_next << " " << nl_it << " " << step_cg << " "
          << est.n_yield_soil << " " << est.n_yield_bldg << " " << est.n_yield_band << " "
          << est.max_epbar_soil << " " << est.max_epbar_bldg << " " << est.band_goct << " "
          << E_kin_A << " " << est.E_el << " " << est.E_hard << " " << est.D_plast << " " << w_s << "\n";
      fsem << (n + 1) << " " << t_next << " " << bstats[0] << " " << bstats[1] << " "
           << (bstats[0] + bstats[1]) << " " << bstats[2] << " " << bstats[3] << " " << bstats[4] << "\n";
      fgap << (n + 1) << " " << ngap << " " << ncav << "\n";
      if ((n + 1) <= 3 || (n + 1) % 20 == 0 || (n + 1) == nsteps || (est.n_yield_soil + est.n_yield_bldg) > 0)
      {
        if ((n + 1) <= 3 || (n + 1) % 10 == 0 || (n + 1) == nsteps)
          std::cout << "  step " << std::setw(3) << (n + 1) << "  t=" << std::fixed << std::setprecision(4) << t_next
                    << "  NL=" << nl_it << "  CG=" << step_cg
                    << "  yGP(S/B)=" << est.n_yield_soil << "/" << est.n_yield_bldg
                    << "  epS=" << std::scientific << std::setprecision(2) << est.max_epbar_soil
                    << "  Dp=" << est.D_plast
                    << "  gap=" << (ncav > 0 ? ngap / ncav : ngap)
                    << "  " << std::fixed << std::setprecision(2) << w_s << " s" << std::endl;
      }
    }
    if (out_every > 0 && (((n + 1) % out_every == 0) || (n + 1) == nsteps))
    {
      const int idx = (n + 1) * m;
      write_vec(uA, outdir + "/results/disp_A_" + std::to_string(idx) + ".petscvec");
      write_vec(vA, outdir + "/results/speed_A_" + std::to_string(idx) + ".petscvec");
    }
  }

  PetscLogDouble t_end;
  PetscTime(&t_end);
  if (g_rank == 0)
    std::cout << "\n[PH-NL] " << nsteps << " coarse steps in " << (t_end - t_loop0)
              << " s | tot NL its=" << tot_nl_its << " | tot CG its=" << tot_cg_its
              << " | MUMPS refactors=" << tot_refactors << std::endl;

  semB.stop();
  semB.destroy();
  nla.destroy();
  KSPDestroy(&kspH); KSPDestroy(&kspA0); KSPDestroy(&kspA_nl);
  KSPDestroy(&spc.kspP); MatDestroy(&spc.P);
  VecScatterDestroy(&spc.sc_to); VecScatterDestroy(&spc.sc_from);
  VecDestroy(&spc.sx); VecDestroy(&spc.sy);
  MatDestroy(&H_schur); MatDestroy(&HB);
  for (Mat* M : {&MtA, &KA, &CA, &MA, &MD_base, &JA0, &J_cur, &K_tan}) if (*M) MatDestroy(M);
  if (DA) MatDestroy(&DA);
  for (Vec* w : {&uA, &vA, &aA, &uAp, &vAp, &f_int, &f_ext, &R_A, &du_free, &du_corr, &tmpA,
                 &modalA, &lam, &lam_prev, &dlam, &vB_free, &R_lam, &r_lam, &cav, &gapv,
                 &sctx.tA, &sctx.sA, &sctx.yB})
    if (*w) VecDestroy(w);
  return 0;
}

int main(int argc, char** argv)
{
  MPI_Init(&argc, &argv);
  int wrank = 0, wsize = 1;
  MPI_Comm_rank(MPI_COMM_WORLD, &wrank);
  MPI_Comm_size(MPI_COMM_WORLD, &wsize);
  MPI_Comm carl_comm = MPI_COMM_NULL, inter_comm = MPI_COMM_NULL;
  MPI_Comm_split(MPI_COMM_WORLD, 0, wrank, &carl_comm);
  int carl_leader = wsize, sem_leader = wsize;
  MPI_Allreduce(&wrank, &carl_leader, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
  MPI_Allreduce(&wsize, &sem_leader,  1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
  MPI_Intercomm_create(carl_comm, 0, MPI_COMM_WORLD, sem_leader, 777, &inter_comm);
  int rc = run_nl(argc, argv, carl_comm, inter_comm);
  MPI_Barrier(carl_comm);
  MPI_Comm_free(&inter_comm);
  MPI_Comm_free(&carl_comm);
  MPI_Finalize();
  return rc;
}
