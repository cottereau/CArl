// ===========================================================================
//  Standalone External Nonlinear Model A Client (libMesh HEX27) for CArl V2
//  Supports BOTH:
//    - NL-2 (Matrix-Free Nested Newton-Schur): exports FREE_NL, APPLY_TANGENT,
//      APPLY_TANGENT_BLK, COMMIT
//    - NL-3 (Zero-Tangent Black-Box IQN-ILS / IQN-MVJ, with -nl_no_tangent 1):
//      exports ONLY FREE_NL (= ADVANCE_A) and COMMIT!
//
//  Reuses ph_nonlinear_material.h bit-for-bit identically to Milestone 1 NL-1
//  (CArl_PH_nonlinear_ssi.cpp) so NL-1 vs NL-2 vs NL-3 comparisons are exact.
//  Connects to CArl_PH_v2 (color 0) as model_id = 1 (color 1, tag 0xCA21).
// ===========================================================================
#include <algorithm>
#include <array>
#include <cerrno>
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
#include <petsctime.h>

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
#include "ph_interface_mc.h"
#include "ph_everstine_fluid.h"
#include "carl_nl_rpc.h"

namespace
{
MPI_Comm g_comm = MPI_COMM_WORLD;
int g_rank = 0;

void die(const std::string& msg)
{
  if (g_rank == 0) std::cerr << "\n[libmesh-NL-client] ERROR: " << msg << std::endl;
  MPI_Abort(MPI_COMM_WORLD, 41);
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
    size_t i = (size_t)(it - t.begin());
    if (i == 0) return v[0];
    double s = (x - t[i - 1]) / (t[i] - t[i - 1]);
    return (1.0 - s) * v[i - 1] + s * v[i];
  }
};

// Precomputed HEX8/HEX27 nonlinear element cache
struct ElemCache
{
  int subdomain = 0;
  bool is_band = false;
  bool is_joint = false;
  double h_elem = 0.0;        // V_e^(1/3) characteristic crack-band size [m]
  double j_norm[3] = {0, 1, 0}; // fixed hoop normal for contraction-joint elements
  int n_nodes = 27;
  int n_qp = 27;
  std::vector<PetscInt> g_dofs;
  std::vector<int> loc_idx;
  std::vector<double> JxW;
  std::vector<double> alpha;
  std::vector<double> dphi;
  std::vector<std::array<double, 6>> sigma0;
  std::vector<carl_nl::GPState> state_n;
  std::vector<carl_nl::GPState> state_tr;
};

// Zero-thickness Q4 split-node interface assembly (Gamma_df rock/dam Mohr-Coulomb contact)
struct InterfaceAssembly
{
  bool active = false;
  carl_nl::IFParams params;
  std::vector<carl_nl::IFQ4Elem> elems;
  double N_q4[4][4] = {};
  Vec u_loc = NULL;
  VecScatter sc_u = NULL;

  struct IFStats
  {
    long n_open = 0, n_slip = 0;
    double max_gap_m = 0.0, max_slip_m = 0.0, D_if = 0.0;
  };

  void load(const std::string& path, const carl_nl::IFParams& p, Vec proto_uA)
  {
    params = p;
    params.finalize();
    carl_nl::q4_gp_shapes(N_q4);

    // Distribute interface elements cleanly across MPI ranks
    std::ifstream f(path);
    if (!f) die("cannot open -nl_if_file: " + path);
    int wsize = 1;
    MPI_Comm_size(g_comm, &wsize);

    std::vector<PetscInt> all_touched;
    std::string line;
    long eid = 0;
    while (std::getline(f, line))
    {
      if (line.empty() || line[0] == '#') continue;
      if (eid % wsize == g_rank)
      {
        std::istringstream ss(line);
        carl_nl::IFQ4Elem el;
        for (int i = 0; i < 24; ++i) ss >> el.g_dofs[i];
        for (int i = 0; i < 3; ++i) ss >> el.n_vec[i];
        for (int i = 0; i < 3; ++i) ss >> el.t1_vec[i];
        for (int i = 0; i < 3; ++i) ss >> el.t2_vec[i];
        for (int q = 0; q < 4; ++q) ss >> el.gp_w[q];
        for (int q = 0; q < 4; ++q)
          for (int c = 0; c < 3; ++c) ss >> el.t0[q][c];
        for (int i = 0; i < 24; ++i) all_touched.push_back((PetscInt)el.g_dofs[i]);
        elems.push_back(el);
      }
      ++eid;
    }

    std::sort(all_touched.begin(), all_touched.end());
    all_touched.erase(std::unique(all_touched.begin(), all_touched.end()), all_touched.end());
    std::map<PetscInt, int> g2l;
    for (size_t i = 0; i < all_touched.size(); ++i) g2l[all_touched[i]] = (int)i;
    for (auto& el : elems)
      for (int i = 0; i < 24; ++i) el.loc_idx[i] = g2l[(PetscInt)el.g_dofs[i]];

    const PetscInt n_u = (PetscInt)all_touched.size();
    VecCreateSeq(PETSC_COMM_SELF, n_u, &u_loc);
    IS is_from, is_to;
    ISCreateGeneral(g_comm, n_u, all_touched.data(), PETSC_COPY_VALUES, &is_from);
    ISCreateStride(PETSC_COMM_SELF, n_u, 0, 1, &is_to);
    VecScatterCreate(proto_uA, is_from, u_loc, is_to, &sc_u);
    ISDestroy(&is_from); ISDestroy(&is_to);

    active = (eid > 0);
    if (g_rank == 0)
      std::cout << "  [IF-MC] loaded " << eid << " Q4 split-node interface elems from " << path
                << " (kn=" << params.kn << ", kt=" << params.kt << ", c0=" << params.c0
                << ", c_res=" << params.c_res << ", phi=" << params.phi_deg << " deg)" << std::endl;
  }

  // Assemble interface nodal forces into f_int (ADD_VALUES) and tangent into K_out (ADD_VALUES)
  // Note: does NOT zero f_int or K_out; called right after NLAssembly::evaluate (before final assembly or with its own assembly).
  IFStats evaluate(Vec u_glob, Vec f_int, Mat K_out, bool assemble_K, bool force_bonded = false)
  {
    IFStats loc;
    if (!active) return loc;

    VecScatterBegin(sc_u, u_glob, u_loc, INSERT_VALUES, SCATTER_FORWARD);
    VecScatterEnd(sc_u, u_glob, u_loc, INSERT_VALUES, SCATTER_FORWARD);
    const PetscScalar* ul = NULL;
    VecGetArrayRead(u_loc, &ul);

    double fe[24], Ke[24 * 24];
    for (auto& el : elems)
    {
      double ue[24];
      for (int i = 0; i < 24; ++i) ue[i] = PetscRealPart(ul[el.loc_idx[i]]);
      std::memset(fe, 0, sizeof(fe));
      if (assemble_K) std::memset(Ke, 0, sizeof(Ke));

      // Local rotation matrix R: rows are n, t1, t2 -> g_loc = R * g_glob
      const double R[3][3] = {
        {el.n_vec[0],  el.n_vec[1],  el.n_vec[2]},
        {el.t1_vec[0], el.t1_vec[1], el.t1_vec[2]},
        {el.t2_vec[0], el.t2_vec[1], el.t2_vec[2]}
      };

      for (int q = 0; q < 4; ++q)
      {
        double g_glob[3] = {0, 0, 0};
        for (int a = 0; a < 4; ++a)
        {
          const double Na = N_q4[q][a];
          for (int c = 0; c < 3; ++c)
            g_glob[c] += Na * (ue[3 * a + c] - ue[12 + 3 * a + c]);
        }
        double g_loc[3] = {0, 0, 0};
        for (int i = 0; i < 3; ++i)
          for (int c = 0; c < 3; ++c) g_loc[i] += R[i][c] * g_glob[c];

        carl_nl::IFEval ev;
        if (force_bonded)
        {
          ev.dt_loc[0] = params.kn * g_loc[0];
          ev.dt_loc[1] = params.kt * g_loc[1];
          ev.dt_loc[2] = params.kt * g_loc[2];
          ev.D_loc[0][0] = params.kn;
          ev.D_loc[1][1] = params.kt;
          ev.D_loc[2][2] = params.kt;
          ev.trial = el.state_n[q];
        }
        else
        {
          carl_nl::evaluate_interface_mc(params, g_loc, el.t0[q], el.state_n[q], ev);
        }
        el.state_tr[q] = ev.trial;

        // Global traction increment dt_glob = R^T * dt_loc
        double dt_g[3] = {0, 0, 0};
        for (int c = 0; c < 3; ++c)
          for (int i = 0; i < 3; ++i) dt_g[c] += R[i][c] * ev.dt_loc[i];

        const double wq = el.gp_w[q];
        for (int a = 0; a < 4; ++a)
        {
          const double wNa = wq * N_q4[q][a];
          for (int c = 0; c < 3; ++c)
          {
            fe[3 * a + c]      += wNa * dt_g[c];
            fe[12 + 3 * a + c] -= wNa * dt_g[c];
          }
        }

        if (assemble_K)
        {
          // Global 3x3 tangent D_g = R^T * D_loc * R
          double DR[3][3] = {}, Dg[3][3] = {};
          for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
              for (int k = 0; k < 3; ++k) DR[i][j] += ev.D_loc[i][k] * R[k][j];
          for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
              for (int k = 0; k < 3; ++k) Dg[i][j] += R[k][i] * DR[k][j];

          for (int a = 0; a < 4; ++a)
            for (int b = 0; b < 4; ++b)
            {
              const double wNab = wq * N_q4[q][a] * N_q4[q][b];
              for (int ci = 0; ci < 3; ++ci)
                for (int cj = 0; cj < 3; ++cj)
                {
                  const double v = wNab * Dg[ci][cj];
                  const int ra_d = 3 * a + ci, ra_r = 12 + 3 * a + ci;
                  const int cb_d = 3 * b + cj, cb_r = 12 + 3 * b + cj;
                  Ke[ra_d * 24 + cb_d] += v;
                  Ke[ra_d * 24 + cb_r] -= v;
                  Ke[ra_r * 24 + cb_d] -= v;
                  Ke[ra_r * 24 + cb_r] += v;
                }
            }
        }

        if (ev.opened)  ++loc.n_open;
        if (ev.slipped) ++loc.n_slip;
        loc.max_gap_m  = std::max(loc.max_gap_m, ev.gap_n);
        loc.max_slip_m = std::max(loc.max_slip_m, ev.slip_mag);
        loc.D_if      += wq * ev.trial.diss;
      }

      PetscInt pd[24];
      for (int i = 0; i < 24; ++i) pd[i] = (PetscInt)el.g_dofs[i];
      if (f_int) VecSetValues(f_int, 24, pd, fe, ADD_VALUES);
      if (assemble_K && K_out) MatSetValues(K_out, 24, pd, 24, pd, Ke, ADD_VALUES);
    }

    VecRestoreArrayRead(u_loc, &ul);
    if (f_int) { VecAssemblyBegin(f_int); VecAssemblyEnd(f_int); }
    if (assemble_K && K_out) { MatAssemblyBegin(K_out, MAT_FINAL_ASSEMBLY); MatAssemblyEnd(K_out, MAT_FINAL_ASSEMBLY); }

    IFStats glob;
    long lc[2] = {loc.n_open, loc.n_slip}, gc[2] = {0, 0};
    MPI_Allreduce(lc, gc, 2, MPI_LONG, MPI_SUM, g_comm);
    glob.n_open = gc[0]; glob.n_slip = gc[1];
    double lm[2] = {loc.max_gap_m, loc.max_slip_m}, gm[2] = {0, 0};
    MPI_Allreduce(lm, gm, 2, MPI_DOUBLE, MPI_MAX, g_comm);
    glob.max_gap_m = gm[0]; glob.max_slip_m = gm[1];
    MPI_Allreduce(&loc.D_if, &glob.D_if, 1, MPI_DOUBLE, MPI_SUM, g_comm);
    return glob;
  }

  void commit()
  {
    for (auto& el : elems)
      for (int q = 0; q < 4; ++q) el.state_n[q] = el.state_tr[q];
  }

  void destroy()
  {
    if (!active) return;
    if (sc_u) VecScatterDestroy(&sc_u);
    if (u_loc) VecDestroy(&u_loc);
    active = false;
  }
};

struct NLAssembly
{
  std::vector<ElemCache> elems;
  std::map<int, carl_nl::MatParams> mat_core;
  std::map<int, carl_nl::MatParams> mat_band;
  Vec u_loc = NULL;
  VecScatter sc_u = NULL;

  void build(libMesh::Mesh& mesh,
             carl::weight_parameter_function& wmask,
             const std::string& dofs_A_path,
             const std::map<int, carl_nl::MatParams>& mats_core,
             Vec proto_uA,
             int elem_order,
             const std::string& preload_path,
             bool geostatic, double K0, double g_acc,
             const std::string& joint_path = "",
             double joint_ft = 0.35e6, double joint_Gf = 50.0,
             double dp_r_nl = 0.0, double dam_cx = -365.0, double dam_cy = 350.0, double dam_cz = 610.0)
  {
    mat_core = mats_core;
    for (const auto& kv : mats_core)
    {
      auto mel = kv.second;
      mel.model = carl_nl::MatModel::ELASTIC;
      mat_band[kv.first] = mel;
    }

    // Optional vertical contraction-joint element list: "cx cy cz nx ny nz"
    std::map<std::tuple<int64_t, int64_t, int64_t>, std::array<double, 3>> joint_map;
    if (!joint_path.empty())
    {
      std::ifstream jf(joint_path);
      if (!jf) die("cannot open -nl_joint_file: " + joint_path);
      std::string ln;
      while (std::getline(jf, ln))
      {
        if (ln.empty() || ln[0] == '#') continue;
        std::istringstream ss(ln);
        double cx, cy, cz, nx, ny, nz;
        if (ss >> cx >> cy >> cz >> nx >> ny >> nz)
        {
          const double nrm = std::sqrt(nx*nx + ny*ny + nz*nz);
          auto key = std::make_tuple((int64_t)std::llround(cx * 1e3),
                                     (int64_t)std::llround(cy * 1e3),
                                     (int64_t)std::llround(cz * 1e3));
          joint_map[key] = {nx/nrm, ny/nrm, nz/nrm};
        }
      }
      if (g_rank == 0)
        std::cout << "  [libmesh-NL-client] loaded " << joint_map.size()
                  << " contraction-joint elements (ft_j=" << joint_ft/1e6 << " MPa)" << std::endl;
    }
    joint_ft_val = joint_ft;
    joint_Gf_val = joint_Gf;

    // Optional centroid-keyed Stage 0 static preload sigma0(e, qp)
    struct PreloadRec { double s[8][6]; };
    std::map<std::tuple<int64_t, int64_t, int64_t>, PreloadRec> preload_map;
    if (!preload_path.empty())
    {
      std::ifstream fb(preload_path, std::ios::binary);
      if (!fb) die("cannot open -nl_preload: " + preload_path);
      int32_t ne_p = 0, ngp_p = 0;
      fb.read(reinterpret_cast<char*>(&ne_p), sizeof(int32_t));
      fb.read(reinterpret_cast<char*>(&ngp_p), sizeof(int32_t));
      if (ngp_p != 8) die("-nl_preload expects ngp=8 (HEX8)");
      std::vector<double> buf((size_t)ne_p * 51);
      fb.read(reinterpret_cast<char*>(buf.data()), (std::streamsize)(buf.size() * sizeof(double)));
      for (int32_t e = 0; e < ne_p; ++e)
      {
        const double* p = &buf[(size_t)e * 51];
        auto key = std::make_tuple((int64_t)std::llround(p[0] * 1e3),
                                   (int64_t)std::llround(p[1] * 1e3),
                                   (int64_t)std::llround(p[2] * 1e3));
        PreloadRec r;
        for (int q = 0; q < 8; ++q)
          for (int c = 0; c < 6; ++c) r.s[q][c] = p[3 + q * 6 + c];
        preload_map[key] = r;
      }
      if (g_rank == 0)
        std::cout << "  [libmesh-NL-client] loaded Stage 0 preload: " << preload_map.size()
                  << " elements from " << preload_path << std::endl;
    }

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
          auto k = std::make_tuple((int64_t)std::llround(x * 1e6),
                                   (int64_t)std::llround(y * 1e6),
                                   (int64_t)std::llround(z * 1e6), comp);
          dof_lookup[k] = (PetscInt)id;
        }
      }
    }

    const unsigned int dim = 3;
    libMesh::FEType fe_type(elem_order == 1 ? libMesh::FIRST : libMesh::SECOND, libMesh::LAGRANGE);
    std::unique_ptr<libMesh::FEBase> fe(libMesh::FEBase::build(dim, fe_type));
    libMesh::QGauss qrule(dim, elem_order == 1 ? libMesh::SECOND : fe_type.default_quadrature_order());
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
      ec.subdomain = (int)elem->subdomain_id();
      if (mat_core.find(ec.subdomain) == mat_core.end())
        die("element subdomain_id " + std::to_string(ec.subdomain) + " missing in physical file");

      const int nn = (int)elem->n_nodes();
      const int nq = (int)qrule.n_points();
      ec.n_nodes = nn;
      ec.n_qp = nq;
      ec.g_dofs.resize((size_t)(3 * nn));
      for (int a = 0; a < nn; ++a)
      {
        const libMesh::Point& pt = elem->point(a);
        const int64_t kx = (int64_t)std::llround(pt(0) * 1e6);
        const int64_t ky = (int64_t)std::llround(pt(1) * 1e6);
        const int64_t kz = (int64_t)std::llround(pt(2) * 1e6);
        for (int c = 0; c < 3; ++c)
        {
          auto it = dof_lookup.find(std::make_tuple(kx, ky, kz, c));
          if (it == dof_lookup.end()) die("node coord not found in dofs_A.txt!");
          ec.g_dofs[(size_t)(c * nn + a)] = it->second;
          all_touched.push_back(it->second);
        }
      }

      ec.JxW.resize((size_t)nq);
      ec.alpha.resize((size_t)nq);
      ec.dphi.resize((size_t)(nq * nn * 3));
      ec.sigma0.resize((size_t)nq);
      ec.state_n.resize((size_t)nq);
      ec.state_tr.resize((size_t)nq);

      bool band_flag = false;
      const double rho_e = mat_core.at(ec.subdomain).rho;
      const PreloadRec* prec = nullptr;
      if (!preload_map.empty())
      {
        libMesh::Point cen = elem->vertex_average();
        auto key = std::make_tuple((int64_t)std::llround(cen(0) * 1e3),
                                   (int64_t)std::llround(cen(1) * 1e3),
                                   (int64_t)std::llround(cen(2) * 1e3));
        auto itp = preload_map.find(key);
        if (itp == preload_map.end()) die("element centroid missing in -nl_preload!");
        prec = &itp->second;
      }
      double vol_e = 0.0;
      for (int q = 0; q < nq; ++q)
      {
        ec.JxW[(size_t)q] = JxW[q];
        vol_e += JxW[q];
        const double al = wmask.get_alpha_BIG(qpts[q]);
        ec.alpha[(size_t)q] = al;
        if (al < 0.99) band_flag = true;
        for (int a = 0; a < nn; ++a)
        {
          ec.dphi[(size_t)((q * nn + a) * 3 + 0)] = dphi[a][q](0);
          ec.dphi[(size_t)((q * nn + a) * 3 + 1)] = dphi[a][q](1);
          ec.dphi[(size_t)((q * nn + a) * 3 + 2)] = dphi[a][q](2);
        }
        std::array<double, 6> s0 = {0, 0, 0, 0, 0, 0};
        if (prec && q < 8)
        {
          for (int c = 0; c < 6; ++c) s0[(size_t)c] = prec->s[q][c];
        }
        else if (geostatic && ec.subdomain == 100 && qpts[q](2) < 0.0)
        {
          // Include geostatic sigma0 in BOTH core and band so band DP trial utilization eta_c is exact!
          const double szz = rho_e * g_acc * qpts[q](2);
          s0 = {K0 * szz, K0 * szz, szz, 0.0, 0.0, 0.0};
        }
        ec.sigma0[(size_t)q] = s0;
      }
      ec.h_elem = std::cbrt(std::max(vol_e, 1e-12));
      if (!joint_map.empty() && ec.subdomain == 101)
      {
        libMesh::Point cen = elem->vertex_average();
        auto jkey = std::make_tuple((int64_t)std::llround(cen(0) * 1e3),
                                    (int64_t)std::llround(cen(1) * 1e3),
                                    (int64_t)std::llround(cen(2) * 1e3));
        auto itj = joint_map.find(jkey);
        if (itj != joint_map.end())
        {
          ec.is_joint = true;
          ec.j_norm[0] = itj->second[0]; ec.j_norm[1] = itj->second[1]; ec.j_norm[2] = itj->second[2];
        }
      }
      // Optional radial rock buffer: outside dp_r_nl from dam center, rock stays strictly elastic
      if (dp_r_nl > 0.0 && ec.subdomain == 100 && !band_flag)
      {
        libMesh::Point cen = elem->vertex_average();
        const double dist = std::sqrt((cen(0)-dam_cx)*(cen(0)-dam_cx) +
                                      (cen(1)-dam_cy)*(cen(1)-dam_cy) +
                                      (cen(2)-dam_cz)*(cen(2)-dam_cz));
        if (dist > dp_r_nl) ec.subdomain = 1000; // elastic rock buffer tag
      }
      ec.is_band = band_flag;
      if (ec.is_band) ++n_band_loc;
      else if (ec.subdomain == 100) ++n_core_soil_loc;
      else ++n_bldg_loc;
      elems.push_back(std::move(ec));
    }

    std::sort(all_touched.begin(), all_touched.end());
    all_touched.erase(std::unique(all_touched.begin(), all_touched.end()), all_touched.end());
    std::map<PetscInt, int> g2l;
    for (size_t i = 0; i < all_touched.size(); ++i) g2l[all_touched[i]] = (int)i;
    for (auto& ec : elems)
    {
      ec.loc_idx.resize(ec.g_dofs.size());
      for (size_t i = 0; i < ec.g_dofs.size(); ++i) ec.loc_idx[i] = g2l[ec.g_dofs[i]];
    }
    const PetscInt n_u = (PetscInt)all_touched.size();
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
      std::cout << "  [libmesh-NL-client] cached " << (glob_cnt[0] + glob_cnt[1] + glob_cnt[2])
                << " HEX27 elems (soil_core=" << glob_cnt[0]
                << ", band_elastic=" << glob_cnt[1] << ", building=" << glob_cnt[2]
                << ", geostatic=" << (geostatic ? "ON" : "OFF") << ")" << std::endl;
  }

  double joint_ft_val = 0.35e6;
  double joint_Gf_val = 50.0;
  double max_band_eta_ever = 0.0; // exact max DP trial utilization across ALL steps AND ALL Newton iterates!

  struct EvalStats
  {
    long n_yield_soil = 0, n_yield_bldg = 0, n_yield_band = 0;
    double max_epbar_soil = 0.0, max_epbar_bldg = 0.0, band_goct = 0.0, band_eta = 0.0;
    double E_el = 0.0, E_hard = 0.0, D_plast = 0.0;
  };

  EvalStats evaluate(Vec u_glob, Vec f_int, Mat K_out, bool assemble_K, bool force_elastic = false)
  {
    VecScatterBegin(sc_u, u_glob, u_loc, INSERT_VALUES, SCATTER_FORWARD);
    VecScatterEnd(sc_u, u_glob, u_loc, INSERT_VALUES, SCATTER_FORWARD);
    const PetscScalar* ul;
    VecGetArrayRead(u_loc, &ul);

    VecZeroEntries(f_int);
    if (assemble_K && K_out) MatZeroEntries(K_out);

    EvalStats loc;
    std::vector<double> ue, fe, Ke;

    for (auto& ec : elems)
    {
      const int nn = ec.n_nodes;
      const int nd = 3 * nn;
      ue.resize((size_t)nd);
      fe.assign((size_t)nd, 0.0);
      if (assemble_K) Ke.assign((size_t)(nd * nd), 0.0);
      for (int i = 0; i < nd; ++i) ue[(size_t)i] = PetscRealPart(ul[ec.loc_idx[(size_t)i]]);

      carl_nl::MatParams mp_loc = (force_elastic || ec.is_band || ec.subdomain == 1000)
                                      ? mat_band.at(ec.subdomain == 1000 ? 100 : ec.subdomain)
                                      : mat_core.at(ec.subdomain);
      if (!force_elastic && !ec.is_band)
      {
        if (mp_loc.model == carl_nl::MatModel::CONCRETE_TENSION && mp_loc.snap_fix)
          mp_loc.h_char = ec.h_elem;
        if (ec.is_joint)
        {
          mp_loc.model = carl_nl::MatModel::JOINT_FIXED;
          mp_loc.ft = joint_ft_val;
          mp_loc.Gf = joint_Gf_val;
          mp_loc.h_char = ec.h_elem;
          mp_loc.j_norm[0] = ec.j_norm[0]; mp_loc.j_norm[1] = ec.j_norm[1]; mp_loc.j_norm[2] = ec.j_norm[2];
        }
      }
      const carl_nl::MatParams& mp = mp_loc;

      for (int q = 0; q < ec.n_qp; ++q)
      {
        const double wq = ec.alpha[(size_t)q] * ec.JxW[(size_t)q];
        const double* dp = &ec.dphi[(size_t)(q * nn * 3)];

        double g[3][3] = {};
        for (int a = 0; a < nn; ++a)
        {
          const double ux = ue[(size_t)a], uy = ue[(size_t)(nn + a)], uz = ue[(size_t)(2 * nn + a)];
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

          // Compute exact DP trial yield utilization eta_c inside Omega_c on EVERY Newton iterate!
          const auto it_dp = mat_core.find(ec.subdomain);
          if (it_dp != mat_core.end() && it_dp->second.model == carl_nl::MatModel::DRUCKER_PRAGER)
          {
            const auto& mdp = it_dp->second;
            const double tr = exx + eyy + ezz;
            const double sxx = ec.sigma0[(size_t)q][0] + mdp.lam * tr + 2.0 * mdp.mu * exx;
            const double syy = ec.sigma0[(size_t)q][1] + mdp.lam * tr + 2.0 * mdp.mu * eyy;
            const double szz = ec.sigma0[(size_t)q][2] + mdp.lam * tr + 2.0 * mdp.mu * ezz;
            const double sxy = ec.sigma0[(size_t)q][3] + mdp.mu * eps[3];
            const double syz = ec.sigma0[(size_t)q][4] + mdp.mu * eps[4];
            const double sxz = ec.sigma0[(size_t)q][5] + mdp.mu * eps[5];
            const double pm = (sxx + syy + szz) / 3.0;
            const double sn = std::sqrt((sxx-pm)*(sxx-pm) + (syy-pm)*(syy-pm) + (szz-pm)*(szz-pm)
                                        + 2.0*(sxy*sxy + syz*syz + sxz*sxz));
            const double cap = std::max(mdp.xi * mdp.cohesion - mdp.eta * pm, 1.0);
            const double eta_gp = sn / cap;
            if (eta_gp > loc.band_eta) loc.band_eta = eta_gp;
          }
        }

        carl_nl::MatEval ev;
        carl_nl::evaluate_constitutive(mp, eps, ec.sigma0[(size_t)q].data(), ec.state_n[(size_t)q], ev);
        ec.state_tr[(size_t)q] = ev.trial_state;

        const double* s_dyn = ev.dsigma;
        for (int a = 0; a < nn; ++a)
        {
          const double dx = dp[3 * a + 0], dy = dp[3 * a + 1], dz = dp[3 * a + 2];
          fe[(size_t)a]          += wq * (dx * s_dyn[0] + dy * s_dyn[3] + dz * s_dyn[5]);
          fe[(size_t)(nn + a)]   += wq * (dy * s_dyn[1] + dx * s_dyn[3] + dz * s_dyn[4]);
          fe[(size_t)(2*nn + a)] += wq * (dz * s_dyn[2] + dy * s_dyn[4] + dx * s_dyn[5]);
        }

        if (assemble_K)
        {
          for (int a = 0; a < nn; ++a)
          {
            const double ax = dp[3 * a + 0], ay = dp[3 * a + 1], az = dp[3 * a + 2];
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
                Ke[(size_t)(ra[ic] * nd + cb[0])] += wq * (BtC[ic][0] * bx + BtC[ic][3] * by + BtC[ic][5] * bz);
                Ke[(size_t)(ra[ic] * nd + cb[1])] += wq * (BtC[ic][1] * by + BtC[ic][3] * bx + BtC[ic][4] * bz);
                Ke[(size_t)(ra[ic] * nd + cb[2])] += wq * (BtC[ic][2] * bz + BtC[ic][4] * by + BtC[ic][5] * bx);
              }
            }
          }
        }

        loc.E_el    += wq * ev.psi_el;
        loc.E_hard  += wq * ev.psi_hard;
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
    double lmax[4] = {loc.max_epbar_soil, loc.max_epbar_bldg, loc.band_goct, loc.band_eta}, gmax[4];
    MPI_Allreduce(lmax, gmax, 4, MPI_DOUBLE, MPI_MAX, g_comm);
    glob.max_epbar_soil = gmax[0]; glob.max_epbar_bldg = gmax[1]; glob.band_goct = gmax[2]; glob.band_eta = gmax[3];
    if (glob.band_eta > max_band_eta_ever) max_band_eta_ever = glob.band_eta;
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

carl_nl::MatModel parse_model(const std::string& s)
{
  if (s == "elastic")          return carl_nl::MatModel::ELASTIC;
  if (s == "j2")               return carl_nl::MatModel::J2_KINISO;
  if (s == "dp")               return carl_nl::MatModel::DRUCKER_PRAGER;
  if (s == "concrete_tension") return carl_nl::MatModel::CONCRETE_TENSION;
  die("unknown material model '" + s + "' (use elastic, j2, dp, or concrete_tension)");
  return carl_nl::MatModel::ELASTIC;
}
} // namespace

static int run_client(int argc, char** argv, MPI_Comm client_comm, MPI_Comm inter_comm)
{
  libMesh::LibMeshInit init(argc, argv, client_comm);
  libMesh::Parallel::Communicator& WorldComm = init.comm();
  g_comm = WorldComm.get();
  g_rank = WorldComm.rank();

  GetPot cl(argc, argv);
  GetPot fp_deck;
  std::string deck, outdir = "work_nl_client";
  if (!cl.search(2, "--inputfile", "-i")) die("usage: -i <dyn deck> -o <out dir> ...");
  deck = cl.next(deck);
  fp_deck.parse_input_file(deck, "#", "\n", " \t\n");
  if (cl.search(2, "--output", "-o")) outdir = cl.next(outdir);

  carl::feti_loop_dyn_params ip;
  get_input_params(fp_deck, ip);
  const carl::NewmarkParams nmA = ip.newmark_A;
  const int m = ip.inner_loop_times;
  if (nmA.beta <= 0.0) die("libmesh_nl_carl_client requires implicit Newmark on A (beta_A > 0)");

  // CLI options (mirrors CArl_PH_nonlinear_ssi + Track III HEX8 / preload / nonsym concrete tension)
  PetscInt max_a_it = 25, out_every = 0, elem_order = 2;
  PetscReal a_rtol = 1e-12, band_lim = 0.0, nl_gamma = -1.0, nl_beta = -1.0;
  PetscBool geostatic = PETSC_FALSE, no_tangent = PETSC_FALSE, warm_u = PETSC_TRUE, nonsym = PETSC_FALSE;
  PetscReal K0 = 0.5, g_acc = 9.81;
  char mesh_path[PETSC_MAX_PATH_LEN] = "", phys_path[PETSC_MAX_PATH_LEN] = "";
  char mask_path[PETSC_MAX_PATH_LEN] = "", mask_idx_path[PETSC_MAX_PATH_LEN] = "";
  char dofs_A_path[PETSC_MAX_PATH_LEN] = "", preload_path[PETSC_MAX_PATH_LEN] = "";
  char soil_mod_s[32] = "elastic", bldg_mod_s[32] = "elastic";
  PetscReal soil_sy = 1e30, soil_c = 1e30, soil_phi = 0.0, soil_Hiso = 0.0, soil_Hkin = 0.0;
  PetscReal bldg_sy = 1e30, bldg_Hiso = 0.0, bldg_Hkin = 0.0;
  PetscReal bldg_ft = 3.6e6, bldg_Gf = 400.0, bldg_hchar = 5.0, bldg_dmax = 0.90;
  PetscBool snap_fix = PETSC_FALSE, reuse_el_pc = PETSC_FALSE;
  PetscReal dp_r_nl = 0.0, dam_cx = -365.0, dam_cy = 350.0, dam_cz = 610.0;
  char joint_path[PETSC_MAX_PATH_LEN] = "", if_path[PETSC_MAX_PATH_LEN] = "", fluid_dir[PETSC_MAX_PATH_LEN] = "";
  PetscReal joint_ft = 0.35e6, joint_Gf = 50.0;
  PetscReal if_kn = 2.0e11, if_kt = 2.0e11, if_c0 = 1.5e6, if_cres = 0.0, if_phi = 60.0, if_ft0 = -1.0, if_dc = 2.0e-3;
  PetscBool if_bonded = PETSC_FALSE;
  PetscReal rho_w = 1000.0, c_w = 1439.0;

  PetscOptionsGetInt(NULL, NULL, "-nl_a_max_it", &max_a_it, NULL);
  PetscOptionsGetInt(NULL, NULL, "-nl_out_every", &out_every, NULL);
  PetscOptionsGetInt(NULL, NULL, "-nl_order", &elem_order, NULL);
  PetscOptionsGetReal(NULL, NULL, "-nl_a_rtol", &a_rtol, NULL);
  PetscOptionsGetReal(NULL, NULL, "-nl_gamma", &nl_gamma, NULL);
  PetscOptionsGetReal(NULL, NULL, "-nl_beta", &nl_beta, NULL);
  PetscOptionsGetReal(NULL, NULL, "-nl_band_strain_limit", &band_lim, NULL);
  PetscOptionsGetBool(NULL, NULL, "-nl_geostatic", &geostatic, NULL);
  PetscOptionsGetBool(NULL, NULL, "-nl_no_tangent", &no_tangent, NULL);
  PetscOptionsGetBool(NULL, NULL, "-nl_warm_u", &warm_u, NULL);
  PetscOptionsGetBool(NULL, NULL, "-nl_nonsym", &nonsym, NULL);
  PetscOptionsGetReal(NULL, NULL, "-nl_K0", &K0, NULL);
  PetscOptionsGetReal(NULL, NULL, "-nl_g", &g_acc, NULL);
  PetscOptionsGetString(NULL, NULL, "-nl_mesh", mesh_path, sizeof(mesh_path), NULL);
  PetscOptionsGetString(NULL, NULL, "-nl_phys", phys_path, sizeof(phys_path), NULL);
  PetscOptionsGetString(NULL, NULL, "-nl_mask", mask_path, sizeof(mask_path), NULL);
  PetscOptionsGetString(NULL, NULL, "-nl_mask_idx", mask_idx_path, sizeof(mask_idx_path), NULL);
  PetscOptionsGetString(NULL, NULL, "-nl_dofs_A", dofs_A_path, sizeof(dofs_A_path), NULL);
  PetscOptionsGetString(NULL, NULL, "-nl_preload", preload_path, sizeof(preload_path), NULL);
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
  PetscOptionsGetReal(NULL, NULL, "-nl_bldg_ft", &bldg_ft, NULL);
  PetscOptionsGetReal(NULL, NULL, "-nl_bldg_Gf", &bldg_Gf, NULL);
  PetscOptionsGetReal(NULL, NULL, "-nl_bldg_hchar", &bldg_hchar, NULL);
  PetscOptionsGetReal(NULL, NULL, "-nl_bldg_dmax", &bldg_dmax, NULL);
  PetscOptionsGetBool(NULL, NULL, "-nl_snap_fix", &snap_fix, NULL);
  PetscOptionsGetBool(NULL, NULL, "-nl_reuse_elastic_pc", &reuse_el_pc, NULL);
  PetscOptionsGetReal(NULL, NULL, "-nl_dp_r_nl", &dp_r_nl, NULL);
  PetscOptionsGetReal(NULL, NULL, "-nl_dam_cx", &dam_cx, NULL);
  PetscOptionsGetReal(NULL, NULL, "-nl_dam_cy", &dam_cy, NULL);
  PetscOptionsGetReal(NULL, NULL, "-nl_dam_cz", &dam_cz, NULL);
  PetscOptionsGetString(NULL, NULL, "-nl_joint_file", joint_path, sizeof(joint_path), NULL);
  PetscOptionsGetReal(NULL, NULL, "-nl_joint_ft", &joint_ft, NULL);
  PetscOptionsGetReal(NULL, NULL, "-nl_joint_Gf", &joint_Gf, NULL);
  PetscOptionsGetString(NULL, NULL, "-nl_if_file", if_path, sizeof(if_path), NULL);
  PetscOptionsGetReal(NULL, NULL, "-nl_if_kn", &if_kn, NULL);
  PetscOptionsGetReal(NULL, NULL, "-nl_if_kt", &if_kt, NULL);
  PetscOptionsGetReal(NULL, NULL, "-nl_if_c0", &if_c0, NULL);
  PetscOptionsGetReal(NULL, NULL, "-nl_if_cres", &if_cres, NULL);
  PetscOptionsGetReal(NULL, NULL, "-nl_if_phi", &if_phi, NULL);
  PetscOptionsGetReal(NULL, NULL, "-nl_if_ft0", &if_ft0, NULL);
  PetscOptionsGetReal(NULL, NULL, "-nl_if_dc", &if_dc, NULL);
  PetscOptionsGetBool(NULL, NULL, "-nl_if_bonded", &if_bonded, NULL);
  PetscOptionsGetString(NULL, NULL, "-nl_fluid_dir", fluid_dir, sizeof(fluid_dir), NULL);
  PetscOptionsGetReal(NULL, NULL, "-nl_rho_w", &rho_w, NULL);
  PetscOptionsGetReal(NULL, NULL, "-nl_c_w", &c_w, NULL);
  if (std::string(bldg_mod_s) == "concrete_tension" || joint_path[0] != '\0' || (if_path[0] != '\0' && !if_bonded))
    nonsym = PETSC_TRUE;

  const double gamma_eff = (nl_gamma > 0.0) ? (double)nl_gamma : nmA.gamma;
  const double beta_eff  = (nl_beta > 0.0)  ? (double)nl_beta
                                            : ((nl_gamma > 0.0) ? 0.25 * (gamma_eff + 0.5) * (gamma_eff + 0.5) : nmA.beta);

  if (g_rank == 0)
  {
    std::cout << "\n[libmesh-NL-client] Standalone Nonlinear Model A ("
              << (no_tangent ? "NL-3 BLACK-BOX: tangent DISABLED" : "NL-2 CALLBACK: FREE_NL + APPLY_TANGENT")
              << ")\n"
              << "  dT_A=" << nmA.deltat << " (beta=" << beta_eff << ", gamma=" << gamma_eff
              << " [file: " << nmA.beta << "," << nmA.gamma << "]), soil=" << soil_mod_s << ", bldg=" << bldg_mod_s
              << ", geostatic=" << (geostatic ? "ON" : "OFF")
              << ", a_rtol=" << a_rtol << std::endl;
    if (out_every > 0) mkdir_p(outdir + "/results");
  }
  MPI_Barrier(g_comm);

  // 1. Constitutive FD tangent self-check
  carl_nl::verify_material_tangents(g_rank);
  if (if_path[0] != '\0') carl_nl::verify_interface_mc_tangent(g_rank);

  // 2. Load operators
  Mat MtA = load_mat(ip.matrix_A.mass_tilde);
  Mat KA  = load_mat(ip.matrix_A.stiffness);
  Mat CA  = load_mat(ip.matrix_A.coupling);
  Mat DA  = NULL;
  auto nonzero = [](Mat M) { PetscReal n; MatNorm(M, NORM_FROBENIUS, &n); return n > 0; };
  if (!ip.matrix_A.damping.empty() && exists(ip.matrix_A.damping))
  { DA = load_mat(ip.matrix_A.damping); if (!nonzero(DA)) MatDestroy(&DA); }

  const double dT        = nmA.deltat;
  const double bdt2_file = nmA.beta * dT * dT;
  const double gdt_file  = nmA.gamma * dT;
  const double bdt2      = beta_eff * dT * dT;
  const double gdt       = gamma_eff * dT;
  const double cM        = 1.0 / bdt2;
  const double cD        = gamma_eff / (beta_eff * dT);

  Mat MA, MD_base, JA0, J_cur, K_tan;
  MatDuplicate(MtA, MAT_COPY_VALUES, &MA);
  MatAXPY(MA, -bdt2_file, KA, DIFFERENT_NONZERO_PATTERN);
  if (DA) MatAXPY(MA, -gdt_file, DA, DIFFERENT_NONZERO_PATTERN);

  MatDuplicate(MA, MAT_COPY_VALUES, &MD_base);
  MatScale(MD_base, cM);
  if (DA) MatAXPY(MD_base, cD, DA, DIFFERENT_NONZERO_PATTERN);

  MatDuplicate(MD_base, MAT_COPY_VALUES, &JA0);
  MatAXPY(JA0, 1.0, KA, DIFFERENT_NONZERO_PATTERN);

  MatDuplicate(JA0, MAT_DO_NOT_COPY_VALUES, &J_cur);
  MatDuplicate(JA0, MAT_DO_NOT_COPY_VALUES, &K_tan);
  MatSetOption(K_tan, MAT_NEW_NONZERO_LOCATIONS, PETSC_FALSE);

  carl::dyn_force_params fp;
  {
    GetPot fparser;
    fparser.parse_input_file(ip.force_prepare_params, "#", "\n", " \t\n");
    carl::get_input_params(fparser, ip.force_prepare_method, fp);
  }
  Vec modalA = load_vec(fp.modal_A);
  Series serA;
  serA.read(fp.time_series_A);

  // 3. Build libMesh assembly cache (HEX8 order=1 or HEX27 order=2)
  libMesh::Mesh mesh(WorldComm, 3);
  mesh.read(std::string(mesh_path));
  mesh.prepare_for_use();
  if (elem_order == 2) mesh.all_second_order(true);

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
        mp.ft = bldg_ft; mp.Gf = bldg_Gf; mp.h_char = bldg_hchar; mp.d_max = bldg_dmax;
        mp.snap_fix = (snap_fix == PETSC_TRUE);
      }
      mp.finalize_elastic();
      mats_core[tag] = mp;
    }
  }

  Vec u_n, v_n, a_n, u_tr, v_tr, a_tr, uAp, vAp, f_int, f_ext, R_A, du, tmpA, tA, sA, u_bak;
  MatCreateVecs(MtA, &u_n, NULL);
  for (Vec* w : {&v_n, &a_n, &u_tr, &v_tr, &a_tr, &uAp, &vAp, &f_int, &f_ext, &R_A, &du, &tmpA, &tA, &sA, &u_bak})
    VecDuplicate(u_n, w);
  for (Vec w : {u_n, v_n, a_n, u_tr, v_tr, a_tr}) VecZeroEntries(w);

  NLAssembly nla;
  nla.build(mesh, wmask, std::string(dofs_A_path), mats_core, u_n,
            (int)elem_order, std::string(preload_path), geostatic == PETSC_TRUE, K0, g_acc,
            std::string(joint_path), joint_ft, joint_Gf, dp_r_nl, dam_cx, dam_cy, dam_cz);

  // Startup check: elastic bulk assembly vs KA
  {
    Vec xchk, y_ka, y_nl, y_kt;
    VecDuplicate(u_n, &xchk); VecDuplicate(u_n, &y_ka); VecDuplicate(u_n, &y_nl); VecDuplicate(u_n, &y_kt);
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
    const double e_f = rel(y_nl, y_ka), e_k = rel(y_kt, y_ka);
    if (g_rank == 0)
      std::cout << "  [libmesh-NL-client] check vs KA: f_el=" << e_f << ", K_el=" << e_k << std::endl;
    if (e_f > 1e-11 || e_k > 1e-11) die("libMesh NL-FEM does not match loaded KA!");
    VecDestroy(&xchk); VecDestroy(&y_ka); VecDestroy(&y_nl); VecDestroy(&y_kt);
  }

  // 3b. Optional Zero-Thickness Split-Node Interface Assembly (Gamma_df rock/dam contact)
  InterfaceAssembly ifa;
  if (if_path[0] != '\0')
  {
    carl_nl::IFParams ifp;
    ifp.kn = if_kn; ifp.kt = if_kt; ifp.c0 = if_c0; ifp.c_res = if_cres; ifp.phi_deg = if_phi; ifp.ft0 = if_ft0; ifp.dc = if_dc;
    ifa.load(std::string(if_path), ifp, u_n);

    // Pre-allocate interface sparsity into K_if0 and merge into JA0, J_cur, K_tan!
    Mat K_if0;
    MatDuplicate(KA, MAT_DO_NOT_COPY_VALUES, &K_if0);
    MatSetOption(K_if0, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_FALSE);
    MatZeroEntries(K_if0);
    ifa.evaluate(u_n, NULL, K_if0, true, true);
    // Add K_if0 to JA0 (elastic bonded reference stiffness!) and rebuild J_cur / K_tan with union sparsity!
    MatAXPY(JA0, 1.0, K_if0, DIFFERENT_NONZERO_PATTERN);
    MatDestroy(&J_cur);
    MatDestroy(&K_tan);
    MatDuplicate(JA0, MAT_COPY_VALUES, &J_cur);
    MatDuplicate(JA0, MAT_DO_NOT_COPY_VALUES, &K_tan);
    MatSetOption(K_tan, MAT_NEW_NONZERO_LOCATIONS, PETSC_FALSE);
    // Also pad MD_base with union sparsity so MatCopy(MD_base, J_cur, SAME_NONZERO_PATTERN) works!
    Mat MD_pad;
    MatDuplicate(JA0, MAT_DO_NOT_COPY_VALUES, &MD_pad);
    MatZeroEntries(MD_pad);
    MatAXPY(MD_pad, 1.0, MD_base, SUBSET_NONZERO_PATTERN);
    MatDestroy(&MD_base);
    MD_base = MD_pad;
    MatDestroy(&K_if0);
  }

  // 3c. Optional Everstine (u, phi) Symmetric Compressible Fluid Reservoir
  carl_nl::EverstineFluid fluid;
  Mat J_aug0 = NULL, J_aug_cur = NULL;
  if (fluid_dir[0] != '\0')
  {
    fluid.init(g_comm, std::string(fluid_dir), u_n, rho_w, c_w, cM, cD);
    J_aug0 = fluid.build_augmented_matrix(JA0, cD);
    fluid.verify_symmetry(J_aug0);
    MatDuplicate(J_aug0, MAT_COPY_VALUES, &J_aug_cur);
  }

  // 4. Factor elastic J_A0 (or J_aug0 via MUMPS sym=2 LDL^T!) & prepare nonlinear solver + optional GMRES(kspA0)
  auto make_mumps_ksp = [&](const char* prefix, Mat M, bool use_lu, bool indefinite_sym) {
    KSP k;
    KSPCreate(g_comm, &k);
    KSPSetOptionsPrefix(k, prefix);
    KSPSetOperators(k, M, M);
    KSPSetType(k, KSPPREONLY);
    PC pc; KSPGetPC(k, &pc);
    PCSetType(pc, use_lu ? PCLU : PCCHOLESKY);
    PCFactorSetMatSolverType(pc, MATSOLVERMUMPS);
    if (!use_lu && indefinite_sym)
    {
      // Force MUMPS sym=2 LDL^T (handles both indefinite Everstine J_aug and DP apex tangents)
      MatSetOption(M, MAT_SYMMETRIC, PETSC_TRUE);
      MatSetOption(M, MAT_SPD, PETSC_FALSE);
    }
    PCFactorSetUpMatSolverType(pc);
    Mat F = NULL;
    PCFactorGetMatrix(pc, &F);
    if (F)
    {
      MatMumpsSetIcntl(F, 14, 150); // generous workspace margin for both LDL^T and LU refactors
      MatMumpsSetIcntl(F, 24, 1);   // null pivot detection safety
    }
    KSPSetFromOptions(k);
    KSPSetUp(k);
    return k;
  };

  Mat J0_sys = fluid.active ? J_aug0 : JA0;
  Mat Jn_sys = fluid.active ? J_aug_cur : J_cur;
  if (!fluid.active)
  {
    Mat Jt; MatTranspose(JA0, MAT_INITIAL_MATRIX, &Jt);
    MatAXPY(Jt, -1.0, JA0, DIFFERENT_NONZERO_PATTERN);
    PetscReal nd = 0, nn = 0;
    MatNorm(Jt, NORM_FROBENIUS, &nd);
    MatNorm(JA0, NORM_FROBENIUS, &nn);
    MatDestroy(&Jt);
    if (g_rank == 0)
      std::cout << "  [libmesh-NL-client] JA0 symmetry check: ||J-J^T||_F/||J||_F = "
                << (nd / std::max((double)nn, 1e-30)) << std::endl;
  }
  // Always use MUMPS sym=2 LDL^T + ICNTL(14)=150 for kspA0 too (prevents sym=1 Cholesky NaN on stiff penalty interfaces!)
  KSP kspA0 = make_mumps_ksp("a0_", J0_sys, false, true);
  if (fluid.active) fluid.verify_inertia(kspA0);
  {
    Vec bchk, xchk, rchk;
    MatCreateVecs(J0_sys, &xchk, &bchk);
    VecDuplicate(bchk, &rchk);
    VecSet(bchk, 1.0);
    KSPSolve(kspA0, bchk, xchk);
    KSPConvergedReason kr = KSP_CONVERGED_ITERATING;
    KSPGetConvergedReason(kspA0, &kr);
    MatMult(J0_sys, xchk, rchk);
    VecAXPY(rchk, -1.0, bchk);
    PetscReal nb = 0.0, nr = 0.0, nx = 0.0;
    VecNorm(bchk, NORM_2, &nb);
    VecNorm(rchk, NORM_2, &nr);
    VecNorm(xchk, NORM_2, &nx);
    const double rel_chk = (double)nr / std::max((double)nb, 1e-30);
    if (g_rank == 0)
      std::cout << "  [libmesh-NL-client] kspA0 startup self-check: reason=" << (int)kr
                << " ||x||=" << nx << " ||J0*x-b||/||b||=" << rel_chk << std::endl;
    VecDestroy(&bchk); VecDestroy(&xchk); VecDestroy(&rchk);
    if (kr < 0 || !std::isfinite((double)nx) || !std::isfinite(rel_chk) || rel_chk > 1e-8)
      die("kspA0 startup linear solve self-check FAILED!");
  }
  MatCopy(J0_sys, Jn_sys, SAME_NONZERO_PATTERN);
  KSP kspA_nl = make_mumps_ksp("anl_", Jn_sys, nonsym == PETSC_TRUE, true);

  // Cost Lever #1 (-nl_reuse_elastic_pc 1): GMRES on exact tangent Jn_sys preconditioned by ONCE-factored kspA0!
  KSP kspA_gmres = NULL;
  if (reuse_el_pc)
  {
    KSPCreate(g_comm, &kspA_gmres);
    KSPSetOptionsPrefix(kspA_gmres, "agmres_");
    KSPSetOperators(kspA_gmres, Jn_sys, Jn_sys);
    KSPSetType(kspA_gmres, KSPGMRES);
    KSPGMRESSetRestart(kspA_gmres, 60);
    KSPSetTolerances(kspA_gmres, 1e-7, 1e-30, PETSC_DEFAULT, 60);
    PC pc; KSPGetPC(kspA_gmres, &pc);
    PCSetType(pc, PCSHELL);
    PCShellSetContext(pc, (void*)kspA0);
    PCShellSetApply(pc, [](PC pc_in, Vec x, Vec y) -> PetscErrorCode {
      void* ctx = NULL;
      PCShellGetContext(pc_in, &ctx);
      return KSPSolve((KSP)ctx, x, y);
    });
    KSPSetFromOptions(kspA_gmres);
    if (g_rank == 0)
      std::cout << "  [libmesh-NL-client] Cost Lever #1 ACTIVE: GMRES(J_cur, P=kspA0_factor) avoids MUMPS refactors!" << std::endl;
  }

  PetscInt L = 0, nA = 0;
  MatGetSize(CA, &L, &nA);
  Vec vL_in, vL_out;
  MatCreateVecs(CA, NULL, &vL_in);
  VecDuplicate(vL_in, &vL_out);

  VecScatter sc_L = NULL;
  Vec seq_L = NULL;
  VecScatterCreateToZero(vL_in, &sc_L, &seq_L);
  std::vector<double> buf_L(g_rank == 0 ? (size_t)L : 1, 0.0);

  auto buf_to_vec = [&](const std::vector<double>& b, Vec v) {
    if (g_rank == 0) {
      PetscScalar* a; VecGetArrayWrite(seq_L, &a);
      for (PetscInt i = 0; i < L; ++i) a[i] = b[(size_t)i];
      VecRestoreArrayWrite(seq_L, &a);
    }
    VecScatterBegin(sc_L, seq_L, v, INSERT_VALUES, SCATTER_REVERSE);
    VecScatterEnd(sc_L, seq_L, v, INSERT_VALUES, SCATTER_REVERSE);
  };
  auto vec_to_buf = [&](Vec v, std::vector<double>& b) {
    VecScatterBegin(sc_L, v, seq_L, INSERT_VALUES, SCATTER_FORWARD);
    VecScatterEnd(sc_L, v, seq_L, INSERT_VALUES, SCATTER_FORWARD);
    if (g_rank == 0) {
      const PetscScalar* a; VecGetArrayRead(seq_L, &a);
      for (PetscInt i = 0; i < L; ++i) b[(size_t)i] = PetscRealPart(a[i]);
      VecRestoreArrayRead(seq_L, &a);
    }
  };

  // Precompute CA^T for fast blocked APPLY_TANGENT_BLK
  Mat CAT = NULL;
  if (!no_tangent) MatTranspose(CA, MAT_INITIAL_MATRIX, &CAT);

  // Handshake with CArl_PH_v2 (rank 0 <-> rank 0 over inter_comm)
  if (g_rank == 0)
  {
    int64_t info[4] = {(int64_t)L, no_tangent ? 0 : 1, (int64_t)nA, 0};
    double  nm[3]   = {dT, beta_eff, gamma_eff};
    MPI_Send(info, 4, MPI_INT64_T, 0, NL_TAG_META, inter_comm);
    MPI_Send(nm,   3, MPI_DOUBLE,  0, NL_TAG_META + 1, inter_comm);
    int64_t ack = 0;
    MPI_Recv(&ack, 1, MPI_INT64_T, 0, NL_TAG_META + 2, inter_comm, MPI_STATUS_IGNORE);
    if (ack != 1) die("CArl_PH_v2 rejected NL client handshake");
  }
  MPI_Barrier(g_comm);

  if (out_every > 0)
  {
    write_vec(u_n, outdir + "/results/disp_A_0.petscvec");
    write_vec(v_n, outdir + "/results/speed_A_0.petscvec");
  }

  // State across RPCs
  int64_t cur_step_n = -1;
  int64_t cur_tag    = 0;
  int64_t next_tag   = 0;
  KSP     cur_ksp    = kspA0;
  NLAssembly::EvalStats last_est;
  InterfaceAssembly::IFStats last_ifst;
  carl_nl::EverstineFluid::FluidStats last_flst;

  std::ofstream wet_log;
  if (g_rank == 0 && (fluid.active || ifa.active))
  {
    mkdir_p(outdir);
    wet_log.open(outdir + "/wet_stats.dat");
    wet_log << "# step t_s E_s_kin E_s_el E_f_kin E_f_pot W_rad p_dyn_max_Pa p_tot_min_Pa n_cavit n_open_if n_slip_if max_gap_mm max_slip_mm D_if_J band_eta max_band_eta_ever\n";
  }

  // Helper: assemble J_cur (and J_aug_cur if fluid active) and select GMRES(kspA0) or MUMPS factor
  auto prepare_nl_ksp = [&](long& n_refact, double& t_fact, bool force_exact_mumps) {
    PetscLogDouble tf0, tf1;
    PetscTime(&tf0);
    MatCopy(MD_base, J_cur, SAME_NONZERO_PATTERN);
    MatAXPY(J_cur, 1.0, K_tan, SAME_NONZERO_PATTERN);
    if (fluid.active) fluid.update_solid_block(J_aug_cur, J_cur);

    if (reuse_el_pc && !force_exact_mumps)
    {
      KSPSetOperators(kspA_gmres, Jn_sys, Jn_sys);
      cur_ksp = kspA_gmres;
      cur_tag = ++next_tag;
    }
    else
    {
      KSPSetOperators(kspA_nl, Jn_sys, Jn_sys);
      KSPSetUp(kspA_nl);
      ++n_refact;
      cur_ksp = kspA_nl;
      cur_tag = ++next_tag;
    }
    PetscTime(&tf1);
    t_fact += (tf1 - tf0);
  };

  auto solve_linear_sys = [&](KSP& ksp_in, Vec rhs_u, Vec rhs_f, Vec sol_u, Vec sol_f,
                              long& n_refact, double& t_fact) {
    auto do_solve = [&](KSP k) -> KSPConvergedReason {
      if (!fluid.active)
      {
        KSPSolve(k, rhs_u, sol_u);
      }
      else
      {
        fluid.pack_aug(rhs_u, rhs_f, fluid.r_aug);
        KSPSolve(k, fluid.r_aug, fluid.dx_aug);
        fluid.unpack_aug(fluid.dx_aug, sol_u, sol_f);
      }
      KSPConvergedReason reason = KSP_CONVERGED_ITERATING;
      KSPGetConvergedReason(k, &reason);
      return reason;
    };
    KSPConvergedReason r = do_solve(ksp_in);
    if (r < 0 && ksp_in == kspA_gmres)
    {
      // Fallback: GMRES did not converge -> refactor exact MUMPS tangent
      PetscLogDouble tf0, tf1;
      PetscTime(&tf0);
      KSPSetOperators(kspA_nl, Jn_sys, Jn_sys);
      KSPSetUp(kspA_nl);
      PetscTime(&tf1);
      t_fact += (tf1 - tf0);
      ++n_refact;
      ksp_in = kspA_nl;
      cur_ksp = kspA_nl;
      r = do_solve(kspA_nl);
    }
    if (r < 0)
    {
      if (g_rank == 0)
        std::cerr << "  [libmesh-NL-client] WARNING: linear solve diverged (reason=" << (int)r
                  << "), retrying with MUMPS ICNTL(14)=300\n";
      PC pc; KSPGetPC(kspA_nl, &pc);
      Mat F = NULL; PCFactorGetMatrix(pc, &F);
      if (F) MatMumpsSetIcntl(F, 14, 300);
      KSPSetOperators(kspA_nl, Jn_sys, Jn_sys);
      KSPSetUp(kspA_nl);
      ++n_refact;
      ksp_in = kspA_nl;
      cur_ksp = kspA_nl;
      r = do_solve(kspA_nl);
      if (r < 0) die("Direct MUMPS solve failed even with ICNTL(14)=300 (reason=" + std::to_string((int)r) + ")");
    }
  };

  // Helper: solve nonlinear Model A for given (step_n, lam_vec) -> populates (u_tr, v_tr, a_tr, phi_tr, cur_ksp, cur_tag)
  auto solve_free_nl = [&](int64_t step_n, Vec lam_vec, int64_t flags,
                           Vec gA_out, int64_t& out_tag, double stats[NL_NSTATS])
  {
    std::memset(stats, 0, NL_NSTATS * sizeof(double));
    const double t_next = (double)(step_n + 1) * dT;

    if (step_n != cur_step_n)
    {
      VecCopy(u_n, uAp); VecAXPY(uAp, dT, v_n); VecAXPY(uAp, (0.5 - beta_eff) * dT * dT, a_n);
      VecCopy(v_n, vAp); VecAXPY(vAp, (1.0 - gamma_eff) * dT, a_n);
      VecCopy(modalA, f_ext);
      VecScale(f_ext, serA.at(t_next));
      VecCopy(uAp, u_tr);
      if (fluid.active) fluid.predict(dT, beta_eff, gamma_eff);
      cur_step_n = step_n;
    }
    else if (!warm_u || (flags & NL_FREE_FLAG_RESET_U))
    {
      VecCopy(uAp, u_tr);
      if (fluid.active) VecCopy(fluid.phi_p, fluid.phi_tr);
    }

    // rhs_const = f_ext - C_A^T lam
    MatMultTranspose(CA, lam_vec, tmpA);
    VecWAXPY(tA, -1.0, tmpA, f_ext); // tA = f_ext - C_A^T lam
    PetscReal norm_fext = 0.0;
    VecNorm(tA, NORM_2, &norm_fext);

    double t_eval = 0.0, t_fact = 0.0, t_solve = 0.0;
    long n_refact = 0;
    long last_fact_ny = -1;
    double last_du_rel = 1.0;
    bool factored_nl = false;
    bool converged = false;
    double norm_R0 = 0.0, prev_r_nrm = 1e300, ls_scale = 1.0;
    int it = 0, ls_tries = 0;
    NLAssembly::EvalStats est;
    InterfaceAssembly::IFStats ifst;

    for (it = 0; it < max_a_it; ++it)
    {
      VecWAXPY(a_tr, -1.0, uAp, u_tr); VecScale(a_tr, cM);
      VecWAXPY(v_tr, gdt, a_tr, vAp);
      if (fluid.active) fluid.update_kinematics(cM, gdt);

      PetscLogDouble te0, te1;
      PetscTime(&te0);
      est = nla.evaluate(u_tr, f_int, K_tan, true, false);
      if (ifa.active) ifst = ifa.evaluate(u_tr, f_int, K_tan, true, if_bonded == PETSC_TRUE);
      PetscTime(&te1);
      t_eval += (te1 - te0);

      // R_A = M_A a_tr + D_A v_tr + f_int (+ f_if) - (f_ext - C_A^T lam) [ - rho_w Q dphi_tr ]
      MatMult(MA, a_tr, R_A);
      if (DA) { MatMult(DA, v_tr, tmpA); VecAXPY(R_A, 1.0, tmpA); }
      VecAXPY(R_A, 1.0, f_int);
      VecAXPY(R_A, -1.0, tA);
      if (fluid.active) fluid.assemble_residuals(v_tr, R_A, tmpA);

      PetscReal r_nrm = 0.0, rf_nrm = 0.0;
      VecNorm(R_A, NORM_2, &r_nrm);
      if (fluid.active)
      {
        VecNorm(fluid.R_f, NORM_2, &rf_nrm);
        r_nrm = std::hypot((double)r_nrm, (double)rf_nrm);
      }
      if (it == 0) norm_R0 = std::max((double)r_nrm, std::max((double)norm_fext, 1e-30));

      const long ny_tot = est.n_yield_soil + est.n_yield_bldg + est.n_yield_band + ifst.n_open + ifst.n_slip;
      if (step_n == 0 && it == 0 && g_rank == 0)
        std::cout << "  [NL-client step 0 it 0] r_nrm=" << r_nrm << " norm_fext=" << norm_fext
                  << " ny_tot=" << ny_tot << " (soil=" << est.n_yield_soil
                  << ", bldg=" << est.n_yield_bldg << ", band=" << est.n_yield_band
                  << ", if_open=" << ifst.n_open << ", if_slip=" << ifst.n_slip << ")" << std::endl;
      if (!std::isfinite((double)r_nrm)) die("Non-finite residual R_A in solve_free_nl!");
      // Zero-overhead backtracking guard ONLY when a nonlinear step overshoots (> 2x prev_r_nrm)
      if (it > 0 && ny_tot > 0 && (double)r_nrm > 2.0 * prev_r_nrm && ls_tries < 4)
      {
        ls_scale *= 0.5;
        ++ls_tries;
        VecWAXPY(u_tr, ls_scale, du, u_bak);
        if (fluid.active) VecAXPY(fluid.phi_tr, -ls_scale, fluid.tmp_f);
        --it;
        continue;
      }
      prev_r_nrm = (double)r_nrm;
      ls_tries = 0;
      ls_scale = 1.0;
      VecCopy(u_tr, u_bak);
      const double rel_r = (double)r_nrm / norm_R0;
      if ((it > 0 && (rel_r <= a_rtol || r_nrm <= 1e-300)) || (it == 0 && r_nrm <= 1e-300))
      {
        converged = true;
        if (ny_tot == 0)
        {
          cur_ksp = kspA0;
          cur_tag = 0;
        }
        else if (!no_tangent)
        {
          const bool need_exact = ((flags & NL_FREE_FLAG_EXACT_TAN) != 0) ||
                                  (!factored_nl) || (ny_tot != last_fact_ny) || (last_du_rel > 1e-5);
          if (need_exact)
          {
            prepare_nl_ksp(n_refact, t_fact, false);
          }
        }
        break;
      }

      // Prepare tangent solver for Newton step
      if (ny_tot == 0)
      {
        cur_ksp = kspA0;
        cur_tag = 0;
      }
      else
      {
        prepare_nl_ksp(n_refact, t_fact, false);
        factored_nl = true;
        last_fact_ny = ny_tot;
      }

      PetscLogDouble ts0, ts1;
      PetscTime(&ts0);
      VecScale(R_A, -1.0);
      if (fluid.active) VecScale(fluid.R_f, -1.0);
      solve_linear_sys(cur_ksp, R_A, fluid.active ? fluid.R_f : NULL, du, fluid.active ? fluid.tmp_f : NULL,
                       n_refact, t_fact);
      PetscTime(&ts1);
      t_solve += (ts1 - ts0);

      PetscReal ndu = 0.0, nu = 0.0;
      VecNorm(du, NORM_2, &ndu);
      VecAXPY(u_tr, 1.0, du);
      if (fluid.active) VecAXPY(fluid.phi_tr, 1.0, fluid.tmp_f);
      VecNorm(u_tr, NORM_2, &nu);
      last_du_rel = (nu > 1e-30) ? (double)(ndu / nu) : (double)ndu;
    }

    if (!converged)
    {
      VecWAXPY(a_tr, -1.0, uAp, u_tr); VecScale(a_tr, cM);
      VecWAXPY(v_tr, gdt, a_tr, vAp);
      if (fluid.active) fluid.update_kinematics(cM, gdt);
      est = nla.evaluate(u_tr, f_int, NULL, false, false);
      if (ifa.active) ifst = ifa.evaluate(u_tr, f_int, NULL, false, if_bonded == PETSC_TRUE);
      MatMult(MA, a_tr, R_A);
      if (DA) { MatMult(DA, v_tr, tmpA); VecAXPY(R_A, 1.0, tmpA); }
      VecAXPY(R_A, 1.0, f_int); VecAXPY(R_A, -1.0, tA);
      PetscReal rn_end = 0.0; VecNorm(R_A, NORM_2, &rn_end);
      if (g_rank == 0)
        std::cout << "  [NL-client UNCONVERGED] step=" << (step_n + 1) << " its=" << it
                  << " r_end=" << rn_end << " rel=" << ((double)rn_end / norm_R0)
                  << " y_soil=" << est.n_yield_soil << " y_bldg=" << est.n_yield_bldg
                  << " if_open=" << ifst.n_open << " if_slip=" << ifst.n_slip << std::endl;
    }

    last_est = est;
    last_ifst = ifst;
    MatMult(CA, v_tr, gA_out);
    out_tag = cur_tag;

    MatMult(MA, v_tr, tmpA);
    PetscScalar vk;
    VecDot(v_tr, tmpA, &vk);

    stats[0]  = (double)est.n_yield_soil;
    stats[1]  = (double)(est.n_yield_bldg + ifst.n_open + ifst.n_slip);
    stats[2]  = (double)est.n_yield_band;
    stats[3]  = est.max_epbar_soil;
    stats[4]  = est.max_epbar_bldg;
    stats[5]  = est.band_goct;
    stats[6]  = 0.5 * PetscRealPart(vk);
    stats[7]  = est.E_el;
    stats[8]  = est.E_hard;
    stats[9]  = est.D_plast + ifst.D_if;
    stats[10] = (double)it;
    stats[11] = (double)n_refact;
    stats[12] = t_eval;
    stats[13] = t_fact;
    stats[14] = t_solve;
    stats[15] = converged ? 1.0 : 0.0;
  };

  // Main RPC server loop
  long tot_free = 0, tot_tan = 0, tot_tan_blk = 0, tot_tan_cols = 0, tot_commits = 0;
  for (;;)
  {
    int64_t hdr[4] = {NL_OP_STOP, 0, 0, 0};
    if (g_rank == 0)
      MPI_Recv(hdr, 4, MPI_INT64_T, 0, NL_TAG_HDR, inter_comm, MPI_STATUS_IGNORE);
    MPI_Bcast(hdr, 4, MPI_INT64_T, 0, g_comm);

    const int op = (int)hdr[0];
    if (op == NL_OP_STOP) break;

    if (op == NL_OP_FREE_NL)
    {
      const int64_t step_n = hdr[1];
      const int64_t flags  = hdr[2];
      if (g_rank == 0)
        MPI_Recv(buf_L.data(), (int)L, MPI_DOUBLE, 0, NL_TAG_VEC_IN, inter_comm, MPI_STATUS_IGNORE);
      buf_to_vec(buf_L, vL_in);

      int64_t out_tag = 0;
      double stats[NL_NSTATS];
      solve_free_nl(step_n, vL_in, flags, vL_out, out_tag, stats);
      ++tot_free;

      vec_to_buf(vL_out, buf_L);
      if (g_rank == 0)
      {
        MPI_Send(&out_tag, 1, MPI_INT64_T, 0, NL_TAG_META, inter_comm);
        MPI_Send(stats, NL_NSTATS, MPI_DOUBLE, 0, NL_TAG_STATS, inter_comm);
        MPI_Send(buf_L.data(), (int)L, MPI_DOUBLE, 0, NL_TAG_VEC_OUT, inter_comm);
      }
    }
    else if (op == NL_OP_APPLY_TANGENT)
    {
      if (no_tangent) die("NL_OP_APPLY_TANGENT called while -nl_no_tangent 1 (NL-3 black-box mode)!");
      if (g_rank == 0)
        MPI_Recv(buf_L.data(), (int)L, MPI_DOUBLE, 0, NL_TAG_VEC_IN, inter_comm, MPI_STATUS_IGNORE);
      buf_to_vec(buf_L, vL_in);

      MatMultTranspose(CA, vL_in, tA);
      long dref = 0; double dtf = 0.0;
      solve_linear_sys(cur_ksp, tA, NULL, sA, NULL, dref, dtf);
      MatMult(CA, sA, vL_out);
      VecScale(vL_out, cD);
      ++tot_tan;

      vec_to_buf(vL_out, buf_L);
      if (g_rank == 0)
        MPI_Send(buf_L.data(), (int)L, MPI_DOUBLE, 0, NL_TAG_VEC_OUT, inter_comm);
    }
    else if (op == NL_OP_APPLY_TANGENT_BLK)
    {
      if (no_tangent) die("NL_OP_APPLY_TANGENT_BLK called while -nl_no_tangent 1 (NL-3 black-box mode)!");
      const PetscInt ncols = (PetscInt)hdr[1];
      std::vector<double> Xbuf(g_rank == 0 ? (size_t)(ncols * L) : 1, 0.0);
      std::vector<double> Ybuf(g_rank == 0 ? (size_t)(ncols * L) : 1, 0.0);
      if (g_rank == 0 && ncols > 0)
        MPI_Recv(Xbuf.data(), (int)(ncols * L), MPI_DOUBLE, 0, NL_TAG_VEC_IN, inter_comm, MPI_STATUS_IGNORE);

      if (ncols > 0)
      {
        if (!fluid.active && cur_ksp != kspA_gmres)
        {
          PetscInt r0, r1;
          VecGetOwnershipRange(vL_in, &r0, &r1);
          const PetscInt m_loc = r1 - r0;
          Mat XL;
          MatCreateDense(g_comm, m_loc, PETSC_DECIDE, L, ncols, NULL, &XL);
          for (PetscInt c = 0; c < ncols; ++c)
          {
            if (g_rank == 0)
              std::memcpy(buf_L.data(), &Xbuf[(size_t)(c * L)], (size_t)L * sizeof(double));
            buf_to_vec(buf_L, vL_in);
            Vec colv;
            MatDenseGetColumnVecWrite(XL, c, &colv);
            VecCopy(vL_in, colv);
            MatDenseRestoreColumnVecWrite(XL, c, &colv);
          }
          MatAssemblyBegin(XL, MAT_FINAL_ASSEMBLY);
          MatAssemblyEnd(XL, MAT_FINAL_ASSEMBLY);

          Mat BA, XA, YL;
          MatMatMult(CAT, XL, MAT_INITIAL_MATRIX, PETSC_DETERMINE, &BA);
          MatDuplicate(BA, MAT_DO_NOT_COPY_VALUES, &XA);
          KSPMatSolve(cur_ksp, BA, XA);
          MatMatMult(CA, XA, MAT_INITIAL_MATRIX, PETSC_DETERMINE, &YL);
          MatScale(YL, cD);

          for (PetscInt c = 0; c < ncols; ++c)
          {
            Vec colv;
            MatDenseGetColumnVecRead(YL, c, &colv);
            vec_to_buf(colv, buf_L);
            MatDenseRestoreColumnVecRead(YL, c, &colv);
            if (g_rank == 0)
              std::memcpy(&Ybuf[(size_t)(c * L)], buf_L.data(), (size_t)L * sizeof(double));
          }
          MatDestroy(&YL); MatDestroy(&XA); MatDestroy(&BA); MatDestroy(&XL);
        }
        else
        {
          // Column-wise solve through augmented fluid Jacobian or GMRES(kspA0)
          long dref = 0; double dtf = 0.0;
          for (PetscInt c = 0; c < ncols; ++c)
          {
            if (g_rank == 0)
              std::memcpy(buf_L.data(), &Xbuf[(size_t)(c * L)], (size_t)L * sizeof(double));
            buf_to_vec(buf_L, vL_in);
            MatMultTranspose(CA, vL_in, tA);
            solve_linear_sys(cur_ksp, tA, NULL, sA, NULL, dref, dtf);
            MatMult(CA, sA, vL_out);
            VecScale(vL_out, cD);
            vec_to_buf(vL_out, buf_L);
            if (g_rank == 0)
              std::memcpy(&Ybuf[(size_t)(c * L)], buf_L.data(), (size_t)L * sizeof(double));
          }
        }
        ++tot_tan_blk;
        tot_tan_cols += ncols;
      }
      if (g_rank == 0 && ncols > 0)
        MPI_Send(Ybuf.data(), (int)(ncols * L), MPI_DOUBLE, 0, NL_TAG_VEC_OUT, inter_comm);
    }
    else if (op == NL_OP_COMMIT)
    {
      const int64_t step_n = hdr[1];
      if (band_lim > 0.0 && last_est.band_goct > band_lim)
        die("Arlequin band strain exceeded limit");
      VecCopy(u_tr, u_n);
      VecCopy(v_tr, v_n);
      VecCopy(a_tr, a_n);
      nla.commit();
      if (ifa.active) ifa.commit();
      if (fluid.active)
      {
        last_flst = fluid.compute_stats(dT);
        fluid.commit();
      }
      cur_step_n = -1; // next step will compute fresh Newmark predictor
      ++tot_commits;

      if (out_every > 0 && ((step_n + 1) % out_every == 0))
      {
        const int idx = (int)(step_n + 1) * m;
        write_vec(u_n, outdir + "/results/disp_A_" + std::to_string(idx) + ".petscvec");
        write_vec(v_n, outdir + "/results/speed_A_" + std::to_string(idx) + ".petscvec");
        if (fluid.active)
          write_vec(fluid.dphi_n, outdir + "/results/dphi_A_" + std::to_string(idx) + ".petscvec");
      }

      MatMult(MA, v_n, tmpA);
      PetscScalar vk;
      VecDot(v_n, tmpA, &vk);
      const double E_s_kin = 0.5 * PetscRealPart(vk);

      if (g_rank == 0 && wet_log.is_open())
      {
        wet_log << (step_n + 1) << " " << std::setprecision(8) << ((step_n + 1) * dT)
                << " " << E_s_kin << " " << last_est.E_el
                << " " << last_flst.E_f_kin << " " << last_flst.E_f_pot << " " << last_flst.W_rad
                << " " << last_flst.p_dyn_max << " " << last_flst.p_tot_min << " " << last_flst.n_cavit
                << " " << last_ifst.n_open << " " << last_ifst.n_slip
                << " " << (1e3 * last_ifst.max_gap_m) << " " << (1e3 * last_ifst.max_slip_m)
                << " " << last_ifst.D_if << " " << last_est.band_eta << " " << nla.max_band_eta_ever << "\n";
        wet_log.flush();
      }

      double stats[NL_NSTATS] = {};
      stats[0] = (double)last_est.n_yield_soil;
      stats[1] = (double)(last_est.n_yield_bldg + last_ifst.n_open + last_ifst.n_slip);
      stats[2] = (double)last_est.n_yield_band;
      stats[3] = last_est.max_epbar_soil;
      stats[4] = last_est.max_epbar_bldg;
      stats[5] = last_est.band_goct;
      stats[6] = E_s_kin + last_flst.E_f_kin;
      stats[7] = last_est.E_el + last_flst.E_f_pot;
      stats[8] = last_est.E_hard;
      stats[9] = last_est.D_plast + last_ifst.D_if + last_flst.W_rad;
      if (g_rank == 0)
        MPI_Send(stats, NL_NSTATS, MPI_DOUBLE, 0, NL_TAG_STATS, inter_comm);
    }
    else if (op == NL_OP_TAYLOR_TEST)
    {
      if (no_tangent) die("NL_OP_TAYLOR_TEST called with -nl_no_tangent 1");
      const int64_t step_n = hdr[1];
      std::vector<double> lam_b(g_rank == 0 ? (size_t)L : 1, 0.0);
      std::vector<double> dir_b(g_rank == 0 ? (size_t)L : 1, 0.0);
      if (g_rank == 0)
      {
        MPI_Recv(lam_b.data(), (int)L, MPI_DOUBLE, 0, NL_TAG_VEC_IN, inter_comm, MPI_STATUS_IGNORE);
        MPI_Recv(dir_b.data(), (int)L, MPI_DOUBLE, 0, NL_TAG_VEC_IN + 1, inter_comm, MPI_STATUS_IGNORE);
      }
      Vec vlam, vdir, g0, g1, Sd, ltmp;
      VecDuplicate(vL_in, &vlam); VecDuplicate(vL_in, &vdir);
      VecDuplicate(vL_in, &g0); VecDuplicate(vL_in, &g1);
      VecDuplicate(vL_in, &Sd); VecDuplicate(vL_in, &ltmp);
      buf_to_vec(lam_b, vlam);
      buf_to_vec(dir_b, vdir);

      int64_t tag0 = 0; double st0[NL_NSTATS];
      solve_free_nl(step_n, vlam, NL_FREE_FLAG_RESET_U | NL_FREE_FLAG_EXACT_TAN, g0, tag0, st0);
      MatMultTranspose(CA, vdir, tA);
      long dref = 0; double dtf = 0.0;
      solve_linear_sys(cur_ksp, tA, NULL, sA, NULL, dref, dtf);
      MatMult(CA, sA, Sd);
      VecScale(Sd, cD);

      const double eps_list[5] = {1e-2, 1e-3, 1e-4, 1e-5, 1e-6};
      double errs[5] = {};
      PetscReal n_Sd = 0.0;
      VecNorm(Sd, NORM_2, &n_Sd);
      for (int k = 0; k < 5; ++k)
      {
        const double eps = eps_list[k];
        VecWAXPY(ltmp, eps, vdir, vlam);
        int64_t tag1 = 0; double st1[NL_NSTATS];
        solve_free_nl(step_n, ltmp, NL_FREE_FLAG_RESET_U, g1, tag1, st1);
        VecAXPY(g1, -1.0, g0);
        VecAXPY(g1, eps, Sd);
        PetscReal ne = 0.0;
        VecNorm(g1, NORM_2, &ne);
        errs[k] = (double)ne / std::max((double)n_Sd, 1e-30);
      }
      solve_free_nl(step_n, vlam, NL_FREE_FLAG_RESET_U | NL_FREE_FLAG_EXACT_TAN, g0, tag0, st0);
      if (g_rank == 0)
        MPI_Send(errs, 5, MPI_DOUBLE, 0, NL_TAG_STATS, inter_comm);
      VecDestroy(&vlam); VecDestroy(&vdir); VecDestroy(&g0);
      VecDestroy(&g1); VecDestroy(&Sd); VecDestroy(&ltmp);
    }
    else
    {
      die("unknown NL_OP: " + std::to_string(op));
    }
  }

  if (g_rank == 0)
    std::cout << "[libmesh-NL-client] finished cleanly | FREE_NL=" << tot_free
              << " | APPLY_TANGENT=" << tot_tan
              << " | APPLY_TANGENT_BLK=" << tot_tan_blk << " (" << tot_tan_cols << " cols)"
              << " | COMMIT=" << tot_commits
              << " | max_band_eta_ever=" << nla.max_band_eta_ever << std::endl;

  if (wet_log.is_open()) wet_log.close();
  fluid.destroy();
  ifa.destroy();
  nla.destroy();
  if (J_aug0) MatDestroy(&J_aug0);
  if (J_aug_cur) MatDestroy(&J_aug_cur);
  if (kspA_gmres) KSPDestroy(&kspA_gmres);
  VecScatterDestroy(&sc_L); VecDestroy(&seq_L);
  VecDestroy(&vL_in); VecDestroy(&vL_out);
  KSPDestroy(&kspA0); KSPDestroy(&kspA_nl);
  if (CAT) MatDestroy(&CAT);
  for (Mat* M : {&MtA, &KA, &CA, &MA, &MD_base, &JA0, &J_cur, &K_tan}) if (*M) MatDestroy(M);
  if (DA) MatDestroy(&DA);
  for (Vec* w : {&u_n, &v_n, &a_n, &u_tr, &v_tr, &a_tr, &uAp, &vAp, &f_int, &f_ext, &R_A, &du, &tmpA, &tA, &sA, &u_bak, &modalA})
    if (*w) VecDestroy(w);
  return 0;
}

int main(int argc, char** argv)
{
  MPI_Init(&argc, &argv);
  int wrank = 0, wsize = 1;
  MPI_Comm_rank(MPI_COMM_WORLD, &wrank);
  MPI_Comm_size(MPI_COMM_WORLD, &wsize);

  // V2 MPMD handshake: color 1 = Model A (matches carl_ph_srv_open color 0 + tag 0xCA21)
  int my_color = 1;
  std::vector<int> all_colors((size_t)wsize, -1);
  MPI_Allgather(&my_color, 1, MPI_INT, all_colors.data(), 1, MPI_INT, MPI_COMM_WORLD);
  int carl_leader = -1;
  for (int r = 0; r < wsize; ++r) { if (all_colors[(size_t)r] == 0) { carl_leader = r; break; } }
  if (carl_leader < 0)
  {
    if (wrank == 0) std::cerr << "[libmesh-NL-client] ERROR: no CArl server (color 0) in MPI_COMM_WORLD\n";
    MPI_Abort(MPI_COMM_WORLD, 42);
  }

  MPI_Comm client_comm = MPI_COMM_NULL, inter_comm = MPI_COMM_NULL;
  MPI_Comm_split(MPI_COMM_WORLD, my_color, wrank, &client_comm);
  MPI_Intercomm_create(client_comm, 0, MPI_COMM_WORLD, carl_leader, 0xCA20 + 1, &inter_comm);

  int rc = run_client(argc, argv, client_comm, inter_comm);

  MPI_Barrier(client_comm);
  MPI_Comm_free(&inter_comm);
  MPI_Comm_free(&client_comm);
  MPI_Finalize();
  return rc;
}
