// ===========================================================================
//  CArl_PH_v2.cpp: Non-Intrusive Matrix-Free Time-PH Coordinator (V2)
//  Supports ALL comparative methodologies on identical meshes & partitions:
//
//    1. Linear V2 (-ph_nl linear):
//       - Transport: -ph_transport mpmd  OR  -ph_transport file:<spool>
//       - Preconditioners:
//           * PC-0 (-ph_pc coupling_op): C_C^{-1} (romain-Time-PH-clean)
//           * PC-1 (-ph_pc sparse): lumped-inertia P_0 + H-orthonormal recycling
//       - Model A: in-process linear PETSc OR external V2 host (SPECFEM3D, id=1)
//       - Model B: external V2 host (SEM3D, id=2) via libcarl_ph_client
//
//    2. NL-2 (-ph_nl newton_schur):
//       - Standalone libmesh_nl_carl_client (id=1) <-> SEM3D V2 (id=2)
//       - 0 dense H_B bytes! Nested Newton-Schur + FCG(mmax=8) + FGMRES fallback
//       - Eisenstat-Walker choice 2 + cross-step/cross-Newton A-DEF2 deflation
//         of exact constant (W, H_B W) + Rayleigh-Ritz compression (48 -> 24)
//       - 0-LINKED Armijo line search + live CORRECT residual guard
//
//    3. NL-3 (-ph_nl iqn_ils | iqn_mvj | aitken):
//       - Zero tangent callbacks from Model A (-nl_no_tangent 1), 0 dense H_B!
//       - P_0^{-1}-preconditioned QR2-filtered IQN-ILS(q=8, c_max=40) & IQN-MVJ
//         (RS-SVD rank <= 64) + 8-step Lanczos omega_0 guard
//       - Concurrent CPU ADVANCE_A || GPU B_LINKED (or pure black-box B mode)
// ===========================================================================
#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <numeric>
#include <sstream>
#include <string>
#include <sys/stat.h>
#include <vector>

#include <mpi.h>
#include <petscksp.h>
#include <petscmat.h>
#include <petscsys.h>
#include <petsctime.h>
#include <petscvec.h>

#include "carl_headers.h"
#include "CArl_loop_dyn.h"
#include "carl_loop_dyn_force_parser.h"
#include "carl_loop_dyn_input_parser.h"
#include "carl_ph_server.h"
#include "carl_nl_rpc.h"
#include "carl_v2_linalg.h"

namespace {

MPI_Comm g_comm = MPI_COMM_WORLD;
int g_rank = 0;

void die(const std::string &msg) {
    if (g_rank == 0) std::cerr << "\n[CArl-V2] ERROR: " << msg << std::endl;
    MPI_Abort(MPI_COMM_WORLD, 51);
}

bool exists(const std::string &p) { struct stat s; return ::stat(p.c_str(), &s) == 0; }

bool mkdir_p(const std::string &p) {
    std::string cur;
    for (size_t i = 0; i <= p.size(); ++i) {
        if (i == p.size() || (p[i] == '/' && i > 0)) {
            cur = p.substr(0, i);
            if (!cur.empty() && ::mkdir(cur.c_str(), 0755) != 0 && errno != EEXIST) return false;
        }
    }
    return exists(p);
}

Mat load_mat(const std::string &p) {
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

Vec load_vec(const std::string &p) {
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

void write_vec(Vec v, const std::string &p) { carl::write_PETSC_vector(v, p, 0, g_comm, 1); }

struct Series {
    std::vector<double> t, v;
    void read(const std::string &p) {
        std::ifstream f(p);
        if (!f) die("cannot open time series: " + p);
        std::string line;
        while (std::getline(f, line)) {
            auto c = line.find('#');
            if (c != std::string::npos) line.resize(c);
            std::istringstream ss(line);
            double ti, vi;
            if (ss >> ti >> vi) { t.push_back(ti); v.push_back(vi); }
        }
        if (t.size() < 2) die("time series too short: " + p);
    }
    double at(double x) const {
        if (x <= t.front()) return v.front();
        if (x >= t.back())  return v.back();
        auto it = std::lower_bound(t.begin(), t.end(), x);
        size_t i = (size_t)(it - t.begin());
        if (i == 0) return v[0];
        double s = (x - t[i - 1]) / (t[i] - t[i - 1]);
        return (1.0 - s) * v[i - 1] + s * v[i];
    }
};

// Read band node coordinates XB[3*NB] in C_B column order from cb_sem.bin (or cf_specfem.bin)
void read_band_xyz_from_bin(const std::string &path, int32_t &L_out, int64_t &NB_out, std::vector<double> &XB) {
    if (!exists(path)) die("missing band coordinates binary: " + path);
    FILE *fp = std::fopen(path.c_str(), "rb");
    if (!fp) die("cannot open " + path);
    int32_t magic = 0, L_in = 0, nn = 0;
    int64_t nnz = 0;
    if (std::fread(&magic, 4, 1, fp) != 1 || magic != 20260501 ||
        std::fread(&L_in, 4, 1, fp) != 1 || std::fread(&nn, 4, 1, fp) != 1 ||
        std::fread(&nnz, 8, 1, fp) != 1)
        die("corrupt CB_MAGIC header in " + path);
    L_out  = L_in;
    NB_out = nn;
    XB.resize(static_cast<size_t>(3 * NB_out));
    if (std::fread(XB.data(), sizeof(double), static_cast<size_t>(3 * NB_out), fp) != static_cast<size_t>(3 * NB_out))
        die("truncated coordinates in " + path);
    std::fclose(fp);
}

// Compute C diag(dinv) C^T
Mat cdct(Mat C, Vec dinv) {
    Mat Cs, R;
    MatDuplicate(C, MAT_COPY_VALUES, &Cs);
    MatDiagonalScale(Cs, NULL, dinv);
    MatMatTransposeMult(Cs, C, MAT_INITIAL_MATRIX, PETSC_DETERMINE, &R);
    MatDestroy(&Cs);
    return R;
}

// Helper: PETSc Vec <-> rank-0 std::vector<double> bridge
struct VecBridge {
    PetscInt N = 0;
    VecScatter sc = NULL;
    Vec seq = NULL;

    void setup(Vec proto) {
        VecGetSize(proto, &N);
        VecScatterCreateToZero(proto, &sc, &seq);
    }
    void to_host0(Vec v, std::vector<double> &h) const {
        VecScatterBegin(sc, v, seq, INSERT_VALUES, SCATTER_FORWARD);
        VecScatterEnd(sc, v, seq, INSERT_VALUES, SCATTER_FORWARD);
        if (g_rank == 0) {
            h.resize(static_cast<size_t>(N));
            const PetscScalar *a;
            VecGetArrayRead(seq, &a);
            for (PetscInt i = 0; i < N; ++i) h[static_cast<size_t>(i)] = PetscRealPart(a[i]);
            VecRestoreArrayRead(seq, &a);
        }
    }
    void from_host0(const std::vector<double> &h, Vec v) const {
        if (g_rank == 0) {
            PetscScalar *a;
            VecGetArrayWrite(seq, &a);
            for (PetscInt i = 0; i < N; ++i) a[i] = h[static_cast<size_t>(i)];
            VecRestoreArrayWrite(seq, &a);
        }
        VecScatterBegin(sc, seq, v, INSERT_VALUES, SCATTER_REVERSE);
        VecScatterEnd(sc, seq, v, INSERT_VALUES, SCATTER_REVERSE);
    }
    void destroy() {
        if (sc) VecScatterDestroy(&sc);
        if (seq) VecDestroy(&seq);
    }
};

// V2 External Model wrapper (owns C_i in CArl; host never sees C_i!)
struct V2ModelWrap {
    carl_ph_srv_t *srv = nullptr;
    int model_id = 2;
    int64_t NB = 0;
    int32_t L = 0;
    Mat C = NULL;           // L x 3*NB (owned 100% in CArl!)
    Vec vL = NULL, fB = NULL, vB = NULL;
    VecBridge brL, brB;
    std::vector<double> f_host, v_host;
    std::vector<double> MB; // [3*NB] lumped mass from host handshake
    int has_mass = 0;
    double t_pass_total = 0.0;
    long n_free = 0, n_linked = 0, n_correct = 0;

    void setup(carl_ph_srv_t *s, int mid, Mat C_mat, const std::string &xb_bin,
               int32_t nsub, double dT, double tau) {
        srv = s; model_id = mid; C = C_mat;
        PetscInt mC, nC;
        MatGetSize(C, &mC, &nC);
        L = static_cast<int32_t>(mC);

        std::vector<double> XB;
        int32_t L_bin = 0;
        if (g_rank == 0) {
            read_band_xyz_from_bin(xb_bin, L_bin, NB, XB);
            if (L_bin != L || 3 * NB != nC) {
                std::ostringstream oss;
                oss << "band mismatch for model " << mid << ": C is " << L << "x" << nC
                    << ", bin has L=" << L_bin << ", NB=" << NB;
                die(oss.str());
            }
        }
        MPI_Bcast(&NB, 1, MPI_INT64_T, 0, g_comm);

        std::vector<double> alpha(static_cast<size_t>(nsub));
        for (int j = 0; j < nsub; ++j) alpha[static_cast<size_t>(j)] = (double)(j + 1) / (double)nsub;

        MB.assign(static_cast<size_t>(3 * NB), 0.0);
        carl_ph_srv_band(srv, model_id, NB, g_rank == 0 ? XB.data() : nullptr,
                         tau, nsub, alpha.data(), dT, MB.data(), &has_mass);

        MatCreateVecs(C, &fB, &vL);
        VecDuplicate(fB, &vB);
        brL.setup(vL);
        brB.setup(fB);
        if (g_rank == 0) {
            f_host.assign(static_cast<size_t>(3 * NB), 0.0);
            v_host.assign(static_cast<size_t>(3 * NB), 0.0);
        }
    }

    // Start non-blocking pass: computes fB = C^T * p_L in CArl (if p_L != nullptr) and sends to host!
    void start_pass(int mode, int64_t n_macro, int32_t k_iter, int64_t flags,
                    const std::vector<double> *p_L, carl_ph_pass_t &pass) {
        if (mode == CARL_FREE) ++n_free;
        else if (mode == CARL_LINKED) ++n_linked;
        else if (mode == CARL_CORRECT) ++n_correct;

        if (mode != CARL_FREE && p_L) {
            brL.from_host0(*p_L, vL);
            MatMultTranspose(C, vL, fB);
            brB.to_host0(fB, f_host);
        }
        carl_ph_srv_start_pass(srv, model_id, mode, n_macro, k_iter, flags,
                               (mode != CARL_FREE && g_rank == 0) ? f_host.data() : nullptr,
                               g_rank == 0 ? v_host.data() : nullptr, &pass);
    }

    // Wait pass and map vB -> y_L = C * vB in CArl!
    void wait_pass(carl_ph_pass_t &pass, std::vector<double> &y_L) {
        carl_ph_srv_wait_pass(srv, &pass);
        brB.from_host0(v_host, vB);
        MatMult(C, vB, vL);
        brL.to_host0(vL, y_L);
    }

    void pass_sync(int mode, int64_t n_macro, int32_t k_iter, int64_t flags,
                   const std::vector<double> *p_L, std::vector<double> &y_L) {
        PetscLogDouble t0, t1;
        PetscTime(&t0);
        carl_ph_pass_t pass;
        start_pass(mode, n_macro, k_iter, flags, p_L, pass);
        wait_pass(pass, y_L);
        PetscTime(&t1);
        t_pass_total += (t1 - t0);
    }

    void destroy() {
        brL.destroy(); brB.destroy();
        if (vL) VecDestroy(&vL);
        if (fB) VecDestroy(&fB);
        if (vB) VecDestroy(&vB);
    }
};

// RPC proxy for standalone libmesh_nl_carl_client (model_id = 1)
struct NLClientProxy {
    MPI_Comm ic = MPI_COMM_NULL;
    int32_t L = 0;
    int has_tangent = 0;
    double dT = 0.0, beta = 0.0, gamma = 0.0;
    long n_free = 0, n_tan = 0, n_tan_blk = 0;
    double t_free = 0.0, t_tan = 0.0;

    void handshake(MPI_Comm inter, int32_t L_exp, double dT_exp) {
        ic = inter;
        L = L_exp;
        int64_t info[4] = {};
        double nm[3] = {};
        if (g_rank == 0) {
            MPI_Recv(info, 4, MPI_INT64_T, 0, NL_TAG_META, ic, MPI_STATUS_IGNORE);
            MPI_Recv(nm,   3, MPI_DOUBLE,  0, NL_TAG_META + 1, ic, MPI_STATUS_IGNORE);
            int64_t ok = (info[0] == L_exp && std::abs(nm[0] - dT_exp) <= 1e-12 * dT_exp) ? 1 : 0;
            MPI_Send(&ok, 1, MPI_INT64_T, 0, NL_TAG_META + 2, ic);
            if (!ok) die("libmesh_nl_carl_client L or dT mismatch");
        }
        MPI_Bcast(info, 4, MPI_INT64_T, 0, g_comm);
        MPI_Bcast(nm,   3, MPI_DOUBLE,  0, g_comm);
        has_tangent = static_cast<int>(info[1]);
        dT = nm[0]; beta = nm[1]; gamma = nm[2];
        if (g_rank == 0)
            std::cout << "  [NL-Client] handshake OK: L=" << L << ", nA=" << info[2]
                      << ", has_tangent=" << has_tangent << ", dT=" << dT << std::endl;
    }

    void free_nl(int64_t step_n, const std::vector<double> &lam, int64_t flags,
                 std::vector<double> &gA_out, int64_t &tag_out, double stats[NL_NSTATS]) {
        PetscLogDouble t0, t1;
        PetscTime(&t0);
        if (g_rank == 0) {
            int64_t hdr[4] = {NL_OP_FREE_NL, step_n, flags, 0};
            MPI_Send(hdr, 4, MPI_INT64_T, 0, NL_TAG_HDR, ic);
            MPI_Send(const_cast<double *>(lam.data()), L, MPI_DOUBLE, 0, NL_TAG_VEC_IN, ic);
            gA_out.resize(static_cast<size_t>(L));
            MPI_Recv(&tag_out, 1, MPI_INT64_T, 0, NL_TAG_META, ic, MPI_STATUS_IGNORE);
            MPI_Recv(stats, NL_NSTATS, MPI_DOUBLE, 0, NL_TAG_STATS, ic, MPI_STATUS_IGNORE);
            MPI_Recv(gA_out.data(), L, MPI_DOUBLE, 0, NL_TAG_VEC_OUT, ic, MPI_STATUS_IGNORE);
        }
        MPI_Bcast(&tag_out, 1, MPI_INT64_T, 0, g_comm);
        MPI_Bcast(stats, NL_NSTATS, MPI_DOUBLE, 0, g_comm);
        PetscTime(&t1);
        t_free += (t1 - t0);
        ++n_free;
    }

    void apply_tangent(const std::vector<double> &x, std::vector<double> &y) {
        PetscLogDouble t0, t1;
        PetscTime(&t0);
        if (g_rank == 0) {
            int64_t hdr[4] = {NL_OP_APPLY_TANGENT, 0, 0, 0};
            MPI_Send(hdr, 4, MPI_INT64_T, 0, NL_TAG_HDR, ic);
            MPI_Send(const_cast<double *>(x.data()), L, MPI_DOUBLE, 0, NL_TAG_VEC_IN, ic);
            y.resize(static_cast<size_t>(L));
            MPI_Recv(y.data(), L, MPI_DOUBLE, 0, NL_TAG_VEC_OUT, ic, MPI_STATUS_IGNORE);
        }
        PetscTime(&t1);
        t_tan += (t1 - t0);
        ++n_tan;
    }

    void apply_tangent_blk(const std::vector<std::vector<double>> &X,
                           std::vector<std::vector<double>> &Y) {
        PetscLogDouble t0, t1;
        PetscTime(&t0);
        const int64_t nc = static_cast<int64_t>(X.size());
        if (g_rank == 0) {
            int64_t hdr[4] = {NL_OP_APPLY_TANGENT_BLK, nc, 0, 0};
            MPI_Send(hdr, 4, MPI_INT64_T, 0, NL_TAG_HDR, ic);
            if (nc > 0) {
                std::vector<double> Xflat(static_cast<size_t>(nc * L));
                std::vector<double> Yflat(static_cast<size_t>(nc * L));
                for (int64_t c = 0; c < nc; ++c)
                    std::memcpy(&Xflat[static_cast<size_t>(c * L)], X[static_cast<size_t>(c)].data(), static_cast<size_t>(L) * sizeof(double));
                MPI_Send(Xflat.data(), static_cast<int>(nc * L), MPI_DOUBLE, 0, NL_TAG_VEC_IN, ic);
                MPI_Recv(Yflat.data(), static_cast<int>(nc * L), MPI_DOUBLE, 0, NL_TAG_VEC_OUT, ic, MPI_STATUS_IGNORE);
                Y.resize(static_cast<size_t>(nc));
                for (int64_t c = 0; c < nc; ++c) {
                    Y[static_cast<size_t>(c)].assign(&Yflat[static_cast<size_t>(c * L)], &Yflat[static_cast<size_t>((c + 1) * L)]);
                }
            }
        }
        PetscTime(&t1);
        t_tan += (t1 - t0);
        ++n_tan_blk;
    }

    void commit(int64_t step_n, double stats[NL_NSTATS]) {
        if (g_rank == 0) {
            int64_t hdr[4] = {NL_OP_COMMIT, step_n, 0, 0};
            MPI_Send(hdr, 4, MPI_INT64_T, 0, NL_TAG_HDR, ic);
            MPI_Recv(stats, NL_NSTATS, MPI_DOUBLE, 0, NL_TAG_STATS, ic, MPI_STATUS_IGNORE);
        }
        MPI_Bcast(stats, NL_NSTATS, MPI_DOUBLE, 0, g_comm);
    }

    void taylor_test(int64_t step_n, const std::vector<double> &lam,
                     const std::vector<double> &dir, double errs[5]) {
        if (g_rank == 0) {
            int64_t hdr[4] = {NL_OP_TAYLOR_TEST, step_n, 0, 0};
            MPI_Send(hdr, 4, MPI_INT64_T, 0, NL_TAG_HDR, ic);
            MPI_Send(const_cast<double *>(lam.data()), L, MPI_DOUBLE, 0, NL_TAG_VEC_IN, ic);
            MPI_Send(const_cast<double *>(dir.data()), L, MPI_DOUBLE, 0, NL_TAG_VEC_IN + 1, ic);
            MPI_Recv(errs, 5, MPI_DOUBLE, 0, NL_TAG_STATS, ic, MPI_STATUS_IGNORE);
        }
        MPI_Bcast(errs, 5, MPI_DOUBLE, 0, g_comm);
    }

    void stop() {
        if (g_rank == 0) {
            int64_t hdr[4] = {NL_OP_STOP, 0, 0, 0};
            MPI_Send(hdr, 4, MPI_INT64_T, 0, NL_TAG_HDR, ic);
        }
    }
};

// Optional precomputed HB_MAGIC reader strictly for Gate G2.0 verification (-ph_check_hb)
void verify_hb_file(const std::string &path, int32_t L, int m_exp, double dt_exp, V2ModelWrap &modB) {
    if (!exists(path)) die("missing -ph_check_hb: " + path);
    std::vector<double> p(static_cast<size_t>(L), 0.0), y_live(static_cast<size_t>(L), 0.0), y_ref(static_cast<size_t>(L), 0.0);
    FILE *fp = nullptr;
    long data_off = 0;
    if (g_rank == 0) {
        fp = std::fopen(path.c_str(), "rb");
        if (!fp) die("cannot open " + path);
        int32_t magic = 0, hdr[7] = {};
        double dt_f = 0.0, chk = 0.0;
        if (std::fread(&magic, 4, 1, fp) != 1 || magic != 20260502 ||
            std::fread(hdr, 4, 7, fp) != 7 || std::fread(&dt_f, 8, 1, fp) != 1 || std::fread(&chk, 8, 1, fp) != 1)
            die("corrupt HB_MAGIC in " + path);
        if (hdr[0] != L || hdr[1] != m_exp || std::abs(dt_f - dt_exp) > 1e-11 * dt_exp)
            die("HB_MAGIC metadata mismatch in " + path);
        data_off = 8L * 4L + 2L * 8L;
    }
    double max_rel = 0.0;
    // Check 4 deterministic random vectors
    for (int iv = 0; iv < 4; ++iv) {
        if (g_rank == 0) {
            uint64_t st = 20261209ULL + 1315423911ULL * static_cast<uint64_t>(iv + 1);
            for (int32_t i = 0; i < L; ++i) {
                st = st * 6364136223846793005ULL + 1442695040888963407ULL;
                p[static_cast<size_t>(i)] = (double)((int64_t)(st >> 11)) * (1.0 / 9007199254740992.0) - 0.5;
            }
        }
        modB.pass_sync(CARL_LINKED, -1, iv, CARL_FLAG_NONE, &p, y_live);
        if (g_rank == 0) {
            std::fseek(fp, data_off, SEEK_SET);
            std::vector<double> row(static_cast<size_t>(L));
            for (int32_t r = 0; r < L; ++r) {
                if (std::fread(row.data(), sizeof(double), static_cast<size_t>(L), fp) != static_cast<size_t>(L))
                    die("truncated HB_MAGIC data");
                y_ref[static_cast<size_t>(r)] = carl_v2::vec_dot(row, p);
            }
            std::vector<double> diff = y_live;
            carl_v2::vec_axpy(diff, -1.0, y_ref);
            const double err = carl_v2::vec_norm2(diff) / std::max(carl_v2::vec_norm2(y_ref), 1e-30);
            if (err > max_rel) max_rel = err;
        }
    }
    if (g_rank == 0) {
        std::fclose(fp);
        std::cout << "  [Gate G2.0] live V2 B_LINKED vs Milestone-1 hb_sem.bin (4 random vecs): max rel_L2 = "
                  << std::scientific << std::setprecision(3) << max_rel << std::fixed << std::endl;
        if (max_rel > 1e-11) die("V2 B_LINKED failed hb_sem.bin parity check!");
    }
}

} // namespace

// ===========================================================================
static int run_v2(int argc, char **argv, MPI_Comm carl_comm, carl_ph_srv_t *srv, const std::string &transport) {
    libMesh::LibMeshInit init(argc, argv, carl_comm);
    g_comm = init.comm().get();
    g_rank = init.comm().rank();

    GetPot cl(argc, argv);
    GetPot fp_deck;
    std::string deck, outdir = "work_v2";
    if (!cl.search(2, "--inputfile", "-i")) die("usage: -i <dyn deck> -o <out dir> ...");
    deck = cl.next(deck);
    fp_deck.parse_input_file(deck, "#", "\n", " \t\n");
    if (cl.search(2, "--output", "-o")) outdir = cl.next(outdir);

    carl::feti_loop_dyn_params ip;
    get_input_params(fp_deck, ip);
    const carl::NewmarkParams nmA = ip.newmark_A, nmB = ip.newmark_B;
    const int m = std::max(1, (int)std::lround(nmA.deltat / nmB.deltat));
    if (std::abs(m * nmB.deltat - nmA.deltat) > 1e-9 * nmA.deltat)
        die("dT_A is not an integer multiple of dt_B");

    // CLI options
    char a_mode_s[32] = "auto", nl_mode_s[32] = "linear", pc_mode_s[32] = "sparse", pc_a_s[32] = "diag";
    char cb_band_path[PETSC_MAX_PATH_LEN] = "", cb_bin_path[PETSC_MAX_PATH_LEN] = "";
    char ca_band_path[PETSC_MAX_PATH_LEN] = "", ca_bin_path[PETSC_MAX_PATH_LEN] = "";
    char cc_path[PETSC_MAX_PATH_LEN] = "", check_hb_path[PETSC_MAX_PATH_LEN] = "";

    PetscInt nsteps = ip.outer_loop_times, mA = 1, out_every = 10;
    PetscInt recycle_max = 128, recycle_keep = 64, fcg_mmax = 60, cg_max_it = 80, nl_max_it = 8;
    PetscInt iqn_q = 8, iqn_cmax = 100, iqn_max_it = 60, mvj_restart = 8, mvj_rmax = 64;
    PetscReal rtol = 1e-11, nl_rtol = 1e-10, ew_eta_max = 0.1, ew_fixed = -1.0, v_quiet = 1e-8;
    PetscReal iqn_eps_qr = 1e-3, iqn_omega0 = -1.0, sigma_noise = 1e-14, band_tau = 1e-5;
    PetscBool run_gates = PETSC_TRUE, gates_only = PETSC_FALSE, norm_D = PETSC_TRUE;
    PetscBool nonsym = PETSC_FALSE, blackbox_B = PETSC_FALSE, pc0_scale = PETSC_TRUE;
    PetscBool use_warm = PETSC_TRUE, use_recycle = PETSC_TRUE;

    PetscOptionsGetString(NULL, NULL, "-ph_A_mode", a_mode_s, sizeof(a_mode_s), NULL);
    PetscOptionsGetString(NULL, NULL, "-ph_nl", nl_mode_s, sizeof(nl_mode_s), NULL);
    PetscOptionsGetString(NULL, NULL, "-ph_pc", pc_mode_s, sizeof(pc_mode_s), NULL);
    PetscOptionsGetString(NULL, NULL, "-ph_pc_A", pc_a_s, sizeof(pc_a_s), NULL);
    PetscOptionsGetString(NULL, NULL, "-ph_cb_band", cb_band_path, sizeof(cb_band_path), NULL);
    PetscOptionsGetString(NULL, NULL, "-ph_cb_bin", cb_bin_path, sizeof(cb_bin_path), NULL);
    PetscOptionsGetString(NULL, NULL, "-ph_ca_band", ca_band_path, sizeof(ca_band_path), NULL);
    PetscOptionsGetString(NULL, NULL, "-ph_ca_bin", ca_bin_path, sizeof(ca_bin_path), NULL);
    PetscOptionsGetString(NULL, NULL, "-ph_cc_mat", cc_path, sizeof(cc_path), NULL);
    PetscOptionsGetString(NULL, NULL, "-ph_check_hb", check_hb_path, sizeof(check_hb_path), NULL);

    PetscOptionsGetInt(NULL, NULL, "-ph_steps", &nsteps, NULL);
    PetscOptionsGetInt(NULL, NULL, "-ph_mA", &mA, NULL);
    PetscOptionsGetInt(NULL, NULL, "-ph_out_every", &out_every, NULL);
    PetscOptionsGetInt(NULL, NULL, "-ph_recycle", &recycle_max, NULL);
    PetscOptionsGetInt(NULL, NULL, "-ph_recycle_keep", &recycle_keep, NULL);
    PetscOptionsGetInt(NULL, NULL, "-ph_fcg_mmax", &fcg_mmax, NULL);
    PetscOptionsGetInt(NULL, NULL, "-ph_cg_max_it", &cg_max_it, NULL);
    PetscOptionsGetInt(NULL, NULL, "-nl_max_it", &nl_max_it, NULL);
    PetscOptionsGetInt(NULL, NULL, "-ph_iqn_q", &iqn_q, NULL);
    PetscOptionsGetInt(NULL, NULL, "-ph_iqn_cmax", &iqn_cmax, NULL);
    PetscOptionsGetInt(NULL, NULL, "-ph_iqn_max_it", &iqn_max_it, NULL);
    PetscOptionsGetInt(NULL, NULL, "-ph_mvj_restart", &mvj_restart, NULL);
    PetscOptionsGetInt(NULL, NULL, "-ph_mvj_rmax", &mvj_rmax, NULL);

    PetscOptionsGetReal(NULL, NULL, "-ph_rtol", &rtol, NULL);
    PetscOptionsGetReal(NULL, NULL, "-nl_rtol", &nl_rtol, NULL);
    PetscOptionsGetReal(NULL, NULL, "-ph_ew_eta_max", &ew_eta_max, NULL);
    PetscOptionsGetReal(NULL, NULL, "-ph_ew_fixed", &ew_fixed, NULL);
    PetscOptionsGetReal(NULL, NULL, "-ph_v_quiet", &v_quiet, NULL);
    PetscOptionsGetReal(NULL, NULL, "-ph_iqn_eps_qr", &iqn_eps_qr, NULL);
    PetscOptionsGetReal(NULL, NULL, "-ph_iqn_omega0", &iqn_omega0, NULL);
    PetscOptionsGetReal(NULL, NULL, "-ph_sigma_noise", &sigma_noise, NULL);
    PetscOptionsGetReal(NULL, NULL, "-ph_tau", &band_tau, NULL);

    PetscOptionsGetBool(NULL, NULL, "-ph_gates", &run_gates, NULL);
    PetscOptionsGetBool(NULL, NULL, "-ph_gates_only", &gates_only, NULL);
    PetscOptionsGetBool(NULL, NULL, "-ph_norm_D", &norm_D, NULL);
    PetscOptionsGetBool(NULL, NULL, "-ph_nonsym", &nonsym, NULL);
    PetscOptionsGetBool(NULL, NULL, "-ph_nl_blackbox_B", &blackbox_B, NULL);
    PetscOptionsGetBool(NULL, NULL, "-ph_pc0_scale", &pc0_scale, NULL);
    PetscOptionsGetBool(NULL, NULL, "-ph_warm", &use_warm, NULL);
    PetscOptionsGetBool(NULL, NULL, "-ph_use_recycle", &use_recycle, NULL);

    std::string nl_mode(nl_mode_s);
    std::string a_mode(a_mode_s);
    std::string pc_mode(pc_mode_s);
    if (a_mode == "auto") {
        if (nl_mode == "newton_schur" || nl_mode == "iqn_ils" || nl_mode == "iqn_mvj" || nl_mode == "aitken")
            a_mode = "nl_client";
        else if (carl_ph_srv_has_model(srv, 1) && transport == "mpmd")
            a_mode = "v2_ext";
        else
            a_mode = "inproc_lin";
    }
    if (recycle_max <= 0) use_recycle = PETSC_FALSE;

    // Resolve default band matrix & binary paths from deck's CouplingMatricesFolder
    auto infer_in_cpl = [&](const std::string &given, const std::string &fname) -> std::string {
        if (!given.empty()) return given;
        std::string dir = ip.matrix_B.coupling;
        auto slash = dir.find_last_of('/');
        dir = (slash == std::string::npos) ? "." : dir.substr(0, slash);
        return dir + "/" + fname;
    };
    std::string cb_mat_p = (cb_band_path[0] != '\0') ? std::string(cb_band_path)
                           : (exists(infer_in_cpl("", "coupling_matrix_micro_band.petscmat"))
                              ? infer_in_cpl("", "coupling_matrix_micro_band.petscmat")
                              : ip.matrix_B.coupling);
    std::string cb_bin_p = infer_in_cpl(cb_bin_path, "cb_sem.bin");
    std::string ca_mat_p = (ca_band_path[0] != '\0') ? std::string(ca_band_path) : ip.matrix_A.coupling;
    std::string ca_bin_p = infer_in_cpl(ca_bin_path, "cf_specfem.bin");
    std::string cc_mat_p = infer_in_cpl(cc_path, "coupling_matrix_mediator.petscmat");

    if (g_rank == 0) {
        std::cout << "\n[CArl-V2] Non-Intrusive Matrix-Free Time-PH Coordinator\n"
                  << "  transport=" << transport << " | A_mode=" << a_mode << " | solver=" << nl_mode
                  << " | pc=" << pc_mode << " (A:" << pc_a_s << ")\n"
                  << "  m=" << m << ", dT_A=" << nmA.deltat << " (beta=" << nmA.beta << ", gamma=" << nmA.gamma
                  << "), dt_B=" << nmB.deltat << ", steps=" << nsteps << "\n"
                  << "  recycle=" << (use_recycle ? recycle_max : 0) << " (keep=" << recycle_keep
                  << "), fcg_mmax=" << fcg_mmax << ", rtol=" << rtol << ", nl_rtol=" << nl_rtol << "\n"
                  << "  out=" << outdir << std::endl;
        if (!mkdir_p(outdir + "/results")) die("cannot create " + outdir + "/results");
    }
    MPI_Barrier(g_comm);

    PetscLogDouble t_setup0, t_setup1;
    PetscTime(&t_setup0);

    // 1. Load C_A, C_B (100% owned inside CArl!) and optional C_C (Coupling_operator)
    Mat CA = load_mat(ca_mat_p);
    Mat CB = load_mat(cb_mat_p);
    Mat CC = exists(cc_mat_p) ? load_mat(cc_mat_p) : NULL;
    PetscInt L_petsc = 0, nA = 0, nB_cols = 0;
    MatGetSize(CA, &L_petsc, &nA);
    MatGetSize(CB, NULL, &nB_cols);
    const int32_t L = static_cast<int32_t>(L_petsc);

    Vec vL_proto, vL_tmp1, vL_tmp2;
    MatCreateVecs(CA, NULL, &vL_proto);
    VecDuplicate(vL_proto, &vL_tmp1);
    VecDuplicate(vL_proto, &vL_tmp2);
    VecBridge brL;
    brL.setup(vL_proto);

    // Norm weights D = diag(C_C) for mesh-independent ||R||_D = sqrt(R^T D^{-1} R)
    std::vector<double> D_diag(static_cast<size_t>(L), 1.0), invD(static_cast<size_t>(L), 1.0);
    std::vector<double> sqrtD(static_cast<size_t>(L), 1.0), invSqrtD(static_cast<size_t>(L), 1.0);
    if (norm_D && CC) {
        MatGetDiagonal(CC, vL_tmp1);
        brL.to_host0(vL_tmp1, D_diag);
        MPI_Bcast(D_diag.data(), L, MPI_DOUBLE, 0, g_comm);
        for (int32_t i = 0; i < L; ++i) {
            const double d = std::max(D_diag[static_cast<size_t>(i)], 1e-30);
            D_diag[static_cast<size_t>(i)]   = d;
            invD[static_cast<size_t>(i)]     = 1.0 / d;
            sqrtD[static_cast<size_t>(i)]    = std::sqrt(d);
            invSqrtD[static_cast<size_t>(i)] = 1.0 / sqrtD[static_cast<size_t>(i)];
        }
    }
    double sum_D = 0.0, sum_D2 = 0.0;
    for (int32_t i = 0; i < L; ++i) {
        sum_D  += D_diag[static_cast<size_t>(i)];
        sum_D2 += D_diag[static_cast<size_t>(i)] * D_diag[static_cast<size_t>(i)];
    }
    const double q_fac = (v_quiet > 0.0) ? ((double)v_quiet / std::max((double)nl_rtol, 1e-12)) : 0.0;
    const double quiet_scale_D = std::max(q_fac * std::sqrt(std::max(sum_D,  1e-30)), 1e-10);
    const double quiet_scale_2 = std::max(q_fac * std::sqrt(std::max(sum_D2, 1e-30)), 1e-10);

    // 2. Connect Model B (SEM3D V2, id=2) via H0..H5 (Gate V2-G-map)
    V2ModelWrap modB;
    modB.setup(srv, 2, CB, cb_bin_p, m, nmA.deltat, band_tau);

    // 3. Connect/setup Model A
    Mat MtA = NULL, KA = NULL, DA = NULL;
    KSP kspA = NULL;
    Vec modalA = NULL, uA = NULL, vA = NULL, aA = NULL, uAp = NULL, vAp = NULL, rA = NULL, tA = NULL, sA = NULL;
    Series serA;
    NLClientProxy nlA;
    V2ModelWrap modA_ext;

    Vec dinvA_pc = NULL;
    if (a_mode == "inproc_lin") {
        MtA = load_mat(ip.matrix_A.mass_tilde);
        KA  = load_mat(ip.matrix_A.stiffness);
        auto nonzero = [](Mat M) { PetscReal n; MatNorm(M, NORM_FROBENIUS, &n); return n > 0; };
        if (!ip.matrix_A.damping.empty() && exists(ip.matrix_A.damping)) {
            DA = load_mat(ip.matrix_A.damping);
            if (!nonzero(DA)) MatDestroy(&DA);
        }
        carl::dyn_force_params fp;
        { GetPot fparser; fparser.parse_input_file(ip.force_prepare_params, "#", "\n", " \t\n"); carl::get_input_params(fparser, ip.force_prepare_method, fp); }
        modalA = load_vec(fp.modal_A);
        serA.read(fp.time_series_A);

        KSPCreate(g_comm, &kspA);
        KSPSetOptionsPrefix(kspA, "a_");
        KSPSetOperators(kspA, MtA, MtA);
        KSPSetType(kspA, KSPPREONLY);
        PC pc; KSPGetPC(kspA, &pc);
        PCSetType(pc, PCCHOLESKY);
        PCFactorSetMatSolverType(pc, MATSOLVERMUMPS);
        KSPSetFromOptions(kspA);
        KSPSetUp(kspA);

        MatCreateVecs(MtA, &uA, NULL);
        for (Vec *w : {&vA, &aA, &uAp, &vAp, &rA, &tA, &sA}) VecDuplicate(uA, w);
        for (Vec w : {uA, vA, aA}) VecZeroEntries(w);

        MatCreateVecs(MtA, &dinvA_pc, NULL);
        if (std::string(pc_a_s) == "lump") {
            Vec ones; VecDuplicate(dinvA_pc, &ones); VecSet(ones, 1.0);
            Mat MA_tmp; MatDuplicate(MtA, MAT_COPY_VALUES, &MA_tmp);
            MatAXPY(MA_tmp, -nmA.beta * nmA.deltat * nmA.deltat, KA, SAME_NONZERO_PATTERN);
            if (DA) MatAXPY(MA_tmp, -nmA.gamma * nmA.deltat, DA, SAME_NONZERO_PATTERN);
            MatMult(MA_tmp, ones, dinvA_pc);
            MatDestroy(&MA_tmp); VecDestroy(&ones);
        } else {
            MatGetDiagonal(MtA, dinvA_pc);
        }
        VecReciprocal(dinvA_pc);
    } else if (a_mode == "nl_client") {
        MPI_Comm icA = carl_ph_srv_intercomm(srv, 1);
        if (icA == MPI_COMM_NULL) die("A_mode=nl_client requires libmesh_nl_carl_client (model_id=1)");
        nlA.handshake(icA, L, nmA.deltat);
        if (nl_mode == "newton_schur" && !nlA.has_tangent)
            die("NL-2 newton_schur requires tangent callbacks (do not pass -nl_no_tangent 1)");

        // Build sparse lumped-inertia diagonal of A for P0 (then immediately discard MtA/KA)
        Mat MtA_tmp = load_mat(ip.matrix_A.mass_tilde);
        MatCreateVecs(MtA_tmp, &dinvA_pc, NULL);
        if (std::string(pc_a_s) == "lump") {
            Mat KA_tmp = load_mat(ip.matrix_A.stiffness);
            MatAXPY(MtA_tmp, -nmA.beta * nmA.deltat * nmA.deltat, KA_tmp, SAME_NONZERO_PATTERN);
            MatDestroy(&KA_tmp);
            if (!ip.matrix_A.damping.empty() && exists(ip.matrix_A.damping)) {
                Mat DA_tmp = load_mat(ip.matrix_A.damping);
                MatAXPY(MtA_tmp, -nmA.gamma * nmA.deltat, DA_tmp, SAME_NONZERO_PATTERN);
                MatDestroy(&DA_tmp);
            }
            Vec ones; VecDuplicate(dinvA_pc, &ones); VecSet(ones, 1.0);
            MatMult(MtA_tmp, ones, dinvA_pc);
            VecDestroy(&ones);
        } else {
            MatGetDiagonal(MtA_tmp, dinvA_pc);
        }
        VecReciprocal(dinvA_pc);
        MatDestroy(&MtA_tmp);
    } else if (a_mode == "v2_ext") {
        modA_ext.setup(srv, 1, CA, ca_bin_p, (int32_t)mA, nmA.deltat, band_tau);
        MatCreateVecs(CA, &dinvA_pc, NULL);
        if (modA_ext.has_mass) {
            std::vector<double> invm(static_cast<size_t>(3 * modA_ext.NB));
            for (size_t i = 0; i < invm.size(); ++i) invm[i] = 1.0 / std::max(modA_ext.MB[i], 1e-30);
            modA_ext.brB.from_host0(invm, dinvA_pc);
        } else {
            VecSet(dinvA_pc, 1.0);
        }
    } else {
        die("unknown -ph_A_mode: " + a_mode);
    }

    // 4. Build Sparse Preconditioner P0 (PC-1 lumped-inertia OR PC-0 Coupling_operator C_C)
    Mat P0 = NULL, P0_seq = NULL;
    KSP kspP0 = NULL, kspP0_seq = NULL;
    Vec dinv_jac = NULL, vseq_r = NULL, vseq_z = NULL;
    int g_size = 1;
    MPI_Comm_size(g_comm, &g_size);
    {
        // Always assemble sparse lumped-inertia P_lump for physical scaling / Rayleigh-Ritz / PC-1
        Vec dinvB_pc;
        MatCreateVecs(CB, &dinvB_pc, NULL);
        if (modB.has_mass) {
            std::vector<double> invm(static_cast<size_t>(3 * modB.NB));
            for (size_t i = 0; i < invm.size(); ++i) invm[i] = 1.0 / std::max(modB.MB[i], 1e-30);
            modB.brB.from_host0(invm, dinvB_pc);
        } else {
            VecSet(dinvB_pc, 1.0);
        }

        const double sclA_pc = (a_mode == "v2_ext") ? (0.5 * nmA.deltat) : (nmA.gamma * nmA.deltat);
        const double sclB_pc = 0.5 * nmA.deltat; // exact trapezoidal impulse weight of m central-diff substeps!
        Mat PA = cdct(CA, dinvA_pc);
        MatScale(PA, sclA_pc);
        Mat PB = cdct(CB, dinvB_pc);
        MatScale(PB, sclB_pc);
        MatAXPY(PA, 1.0, PB, DIFFERENT_NONZERO_PATTERN);
        MatDestroy(&PB);
        VecDestroy(&dinvB_pc);

        if (pc_mode == "coupling_op") {
            if (!CC) die("-ph_pc coupling_op (PC-0) requires coupling_matrix_mediator.petscmat (-ph_cc_mat)");
            MatDuplicate(CC, MAT_COPY_VALUES, &P0);
            if (pc0_scale) {
                Vec dP, dC;
                VecDuplicate(vL_proto, &dP); VecDuplicate(vL_proto, &dC);
                MatGetDiagonal(PA, dP); MatGetDiagonal(P0, dC);
                PetscReal nP, nC;
                VecNorm(dP, NORM_1, &nP); VecNorm(dC, NORM_1, &nC);
                const double kappa = (nC > 0.0) ? (double)(nP / nC) : 1.0;
                MatScale(P0, kappa);
                if (g_rank == 0)
                    std::cout << "  [PC-0] Coupling_operator C_C scaled by kappa=" << std::scientific << kappa
                              << std::fixed << " (romain-Time-PH-clean)" << std::endl;
                VecDestroy(&dP); VecDestroy(&dC);
            }
            MatDestroy(&PA);
        } else {
            P0 = PA; // sparse lumped-inertia PC-1
        }

        if (pc_mode == "sparse" || pc_mode == "coupling_op") {
            if (g_size > 1 && L <= 12000) {
                // Gather small/medium P0 to rank 0 for 1-rank local MUMPS (~1.5 ms vs ~140 ms distributed!)
                IS is_all;
                ISCreateStride(PETSC_COMM_SELF, (g_rank == 0) ? L : 0, 0, 1, &is_all);
                Mat *sub = nullptr;
                MatCreateSubMatrices(P0, 1, &is_all, &is_all, MAT_INITIAL_MATRIX, &sub);
                if (g_rank == 0) {
                    P0_seq = sub[0];
                    KSPCreate(PETSC_COMM_SELF, &kspP0_seq);
                    KSPSetOptionsPrefix(kspP0_seq, "php_");
                    KSPSetOperators(kspP0_seq, P0_seq, P0_seq);
                    KSPSetType(kspP0_seq, KSPPREONLY);
                    PC pc; KSPGetPC(kspP0_seq, &pc);
                    PCSetType(pc, PCCHOLESKY);
                    PCFactorSetMatSolverType(pc, MATSOLVERMUMPS);
                    KSPSetFromOptions(kspP0_seq);
                    KSPSetUp(kspP0_seq);
                    VecCreateSeq(PETSC_COMM_SELF, L, &vseq_r);
                    VecCreateSeq(PETSC_COMM_SELF, L, &vseq_z);
                    std::cout << "  [PC] Rank-0 local MUMPS Cholesky on P0 (" << L << "x" << L << ")" << std::endl;
                } else {
                    MatDestroy(&sub[0]);
                }
                PetscFree(sub);
                ISDestroy(&is_all);
            } else {
                KSPCreate(g_comm, &kspP0);
                KSPSetOptionsPrefix(kspP0, "php_");
                KSPSetOperators(kspP0, P0, P0);
                KSPSetType(kspP0, KSPPREONLY);
                PC pc; KSPGetPC(kspP0, &pc);
                PCSetType(pc, PCCHOLESKY);
                PCFactorSetMatSolverType(pc, MATSOLVERMUMPS);
                KSPSetFromOptions(kspP0);
                KSPSetUp(kspP0);
            }
        } else if (pc_mode == "jacobi") {
            VecDuplicate(vL_proto, &dinv_jac);
            MatGetDiagonal(P0, dinv_jac);
            VecReciprocal(dinv_jac);
        } else if (pc_mode != "none") {
            die("-ph_pc must be sparse, coupling_op, jacobi, or none");
        }
    }
    VecDestroy(&dinvA_pc);

    // Helper: z = P0^{-1} r (all on rank-0 std::vector<double>, collective on g_comm)
    auto apply_P0_inv = [&](const std::vector<double> &r, std::vector<double> &z) {
        if (pc_mode == "none") {
            if (g_rank == 0) z = r;
            return;
        }
        if (kspP0_seq || (g_size > 1 && L <= 12000 && (pc_mode == "sparse" || pc_mode == "coupling_op"))) {
            if (g_rank == 0) {
                PetscScalar *a = nullptr;
                VecGetArrayWrite(vseq_r, &a);
                for (int32_t i = 0; i < L; ++i) a[i] = r[static_cast<size_t>(i)];
                VecRestoreArrayWrite(vseq_r, &a);
                KSPSolve(kspP0_seq, vseq_r, vseq_z);
                const PetscScalar *b = nullptr;
                VecGetArrayRead(vseq_z, &b);
                z.resize(static_cast<size_t>(L));
                for (int32_t i = 0; i < L; ++i) z[static_cast<size_t>(i)] = PetscRealPart(b[i]);
                VecRestoreArrayRead(vseq_z, &b);
            }
            return;
        }
        brL.from_host0(r, vL_tmp1);
        if (kspP0) KSPSolve(kspP0, vL_tmp1, vL_tmp2);
        else       VecPointwiseMult(vL_tmp2, dinv_jac, vL_tmp1);
        brL.to_host0(vL_tmp2, z);
    };

    auto apply_P0_mat = [&](const std::vector<double> &x, std::vector<double> &y) {
        brL.from_host0(x, vL_tmp1);
        MatMult(P0, vL_tmp1, vL_tmp2);
        brL.to_host0(vL_tmp2, y);
    };

    // Helper: linear A apply S_A x (for inproc_lin or v2_ext)
    auto apply_SA_lin = [&](const std::vector<double> &x, std::vector<double> &y) {
        if (a_mode == "inproc_lin") {
            brL.from_host0(x, vL_tmp1);
            MatMultTranspose(CA, vL_tmp1, tA);
            KSPSolve(kspA, tA, sA);
            MatMult(CA, sA, vL_tmp2);
            VecScale(vL_tmp2, nmA.gamma * nmA.deltat);
            brL.to_host0(vL_tmp2, y);
        } else if (a_mode == "v2_ext") {
            modA_ext.pass_sync(CARL_LINKED, -1, 0, CARL_FLAG_NONE, &x, y);
        } else {
            nlA.apply_tangent(x, y);
        }
    };

    // Concurrent matvec: S x = S_A x + H_B x, returning BOTH sA and hB!
    auto apply_S_split = [&](const std::vector<double> &x,
                             std::vector<double> &sA_out,
                             std::vector<double> &hB_out) {
        carl_ph_pass_t passB;
        modB.start_pass(CARL_LINKED, -1, 0, CARL_FLAG_NONE, &x, passB);
        // Overlap Model A on CPU while Model B runs on MI250X GPU!
        apply_SA_lin(x, sA_out);
        modB.wait_pass(passB, hB_out);
    };

    PetscTime(&t_setup1);
    if (g_rank == 0)
        std::cout << "  [CArl-V2] setup complete in " << std::fixed << std::setprecision(2)
                  << (t_setup1 - t_setup0) << " s (0 dense H bytes)" << std::endl;

    // 5. Startup Verification Gates (--carl-gates / -ph_gates 1)
    if (run_gates) {
        if (g_rank == 0) std::cout << "\n  --- Running V2 Startup Verification Gates ---" << std::endl;
        std::vector<double> z0(static_cast<size_t>(L), 0.0), p1(static_cast<size_t>(L), 0.0),
                            p2(static_cast<size_t>(L), 0.0), p12(static_cast<size_t>(L), 0.0);
        std::vector<double> y0, y1, y2, y12;
        if (g_rank == 0) {
            uint64_t st = 2026120901ULL;
            auto next_u = [&]() {
                st = st * 6364136223846793005ULL + 1442695040888963407ULL;
                return (double)((int64_t)(st >> 11)) * (1.0 / 9007199254740992.0) - 0.5;
            };
            for (int32_t i = 0; i < L; ++i) {
                p1[static_cast<size_t>(i)]  = next_u();
                p2[static_cast<size_t>(i)]  = next_u();
                p12[static_cast<size_t>(i)] = 1.7 * p1[static_cast<size_t>(i)] - 0.8 * p2[static_cast<size_t>(i)];
            }
        }
        // V2-G-zero: LINKED(0) == 0.0
        modB.pass_sync(CARL_LINKED, -1, 0, CARL_FLAG_NONE, &z0, y0);
        double n_zero = (g_rank == 0) ? carl_v2::vec_norm2(y0) : 0.0;
        MPI_Bcast(&n_zero, 1, MPI_DOUBLE, 0, g_comm);
        if (g_rank == 0) std::cout << "  [V2-G-zero] ||H_B(0)||_2 = " << std::scientific << n_zero << std::fixed << std::endl;
        if (n_zero > 1e-15) die("Gate V2-G-zero failed (affine leak into LINKED)!");

        // V2-G-lin & V2-G-sym
        modB.pass_sync(CARL_LINKED, -1, 1, CARL_FLAG_NONE, &p1, y1);
        modB.pass_sync(CARL_LINKED, -1, 2, CARL_FLAG_NONE, &p2, y2);
        modB.pass_sync(CARL_LINKED, -1, 3, CARL_FLAG_NONE, &p12, y12);
        double lin_err = 0.0, sym_err = 0.0;
        if (g_rank == 0) {
            std::vector<double> lin_ref(static_cast<size_t>(L));
            for (int32_t i = 0; i < L; ++i)
                lin_ref[static_cast<size_t>(i)] = 1.7 * y1[static_cast<size_t>(i)] - 0.8 * y2[static_cast<size_t>(i)];
            std::vector<double> diff = y12;
            carl_v2::vec_axpy(diff, -1.0, lin_ref);
            lin_err = carl_v2::vec_norm2(diff) / std::max(carl_v2::vec_norm2(lin_ref), 1e-30);
            const double xHy = carl_v2::vec_dot(p1, y2);
            const double yHx = carl_v2::vec_dot(p2, y1);
            sym_err = std::abs(xHy - yHx) / std::max(std::abs(xHy), 1e-30);
            std::cout << "  [V2-G-lin ] ||H_B(ap+bq) - (aH_Bp+bH_Bq)|| / ||.|| = " << std::scientific << lin_err << "\n"
                      << "  [V2-G-sym ] |p1^T H_B p2 - p2^T H_B p1| / |p1^T H_B p2| = " << sym_err << std::fixed << std::endl;
        }
        MPI_Bcast(&lin_err, 1, MPI_DOUBLE, 0, g_comm);
        MPI_Bcast(&sym_err, 1, MPI_DOUBLE, 0, g_comm);
        if (lin_err > 1e-12) die("Gate V2-G-lin failed!");
        if (sym_err > 1e-12) die("Gate V2-G-sym failed!");

        // V2-G-rep: FREE(t=0) vs CORRECT(0)
        std::vector<double> vf0, vc0;
        modB.pass_sync(CARL_FREE, 0, 0, CARL_FLAG_RESTORE | CARL_FLAG_RESET_PREV, nullptr, vf0);
        modB.pass_sync(CARL_CORRECT, 0, 0, CARL_FLAG_NO_COMMIT, &z0, vc0);
        double rep_err = 0.0;
        if (g_rank == 0) {
            std::vector<double> diff = vc0;
            carl_v2::vec_axpy(diff, -1.0, vf0);
            rep_err = carl_v2::vec_norm2(diff) / std::max(carl_v2::vec_norm2(vf0), 1.0);
            std::cout << "  [V2-G-rep ] ||CORRECT(0) - FREE|| = " << std::scientific << rep_err << std::fixed << std::endl;
        }
        MPI_Bcast(&rep_err, 1, MPI_DOUBLE, 0, g_comm);
        if (rep_err > 1e-14) die("Gate V2-G-rep failed (SAVE/RESTORE incomplete)!");

        // Optional Gate G2.0 check against Milestone 1 hb_sem.bin
        if (check_hb_path[0] != '\0') {
            verify_hb_file(std::string(check_hb_path), L, m, nmB.deltat, modB);
        }

        // Dual-V2 external Model A startup gates (e.g., Track II SPECFEM3D)
        if (a_mode == "v2_ext") {
            std::vector<double> ay0, ay1, ay2, ay12, avf0, avc0;
            modA_ext.pass_sync(CARL_LINKED, -1, 0, CARL_FLAG_NONE, &z0, ay0);
            double an0 = (g_rank == 0) ? carl_v2::vec_norm2(ay0) : 0.0;
            MPI_Bcast(&an0, 1, MPI_DOUBLE, 0, g_comm);
            if (g_rank == 0) std::cout << "  [V2-G-zero A] ||H_A(0)||_2 = " << std::scientific << an0 << std::fixed << std::endl;
            if (an0 > 1e-15) die("Gate V2-G-zero (Model A) failed!");

            modA_ext.pass_sync(CARL_LINKED, -1, 1, CARL_FLAG_NONE, &p1, ay1);
            modA_ext.pass_sync(CARL_LINKED, -1, 2, CARL_FLAG_NONE, &p2, ay2);
            modA_ext.pass_sync(CARL_LINKED, -1, 3, CARL_FLAG_NONE, &p12, ay12);
            double alin = 0.0, asym = 0.0;
            if (g_rank == 0) {
                std::vector<double> lref(static_cast<size_t>(L));
                for (int32_t i = 0; i < L; ++i)
                    lref[static_cast<size_t>(i)] = 1.7 * ay1[static_cast<size_t>(i)] - 0.8 * ay2[static_cast<size_t>(i)];
                std::vector<double> diff = ay12; carl_v2::vec_axpy(diff, -1.0, lref);
                alin = carl_v2::vec_norm2(diff) / std::max(carl_v2::vec_norm2(lref), 1e-30);
                const double xHy = carl_v2::vec_dot(p1, ay2), yHx = carl_v2::vec_dot(p2, ay1);
                asym = std::abs(xHy - yHx) / std::max(std::abs(xHy), 1e-30);
                std::cout << "  [V2-G-lin  A] ||H_A(ap+bq)-(aH_Ap+bH_Aq)||/||.|| = " << std::scientific << alin << "\n"
                          << "  [V2-G-sym  A] |p1^T H_A p2 - p2^T H_A p1|/|.|     = " << asym << std::fixed << std::endl;
            }
            MPI_Bcast(&alin, 1, MPI_DOUBLE, 0, g_comm);
            MPI_Bcast(&asym, 1, MPI_DOUBLE, 0, g_comm);
            if (alin > 1e-12) die("Gate V2-G-lin (Model A) failed!");
            if (asym > 1e-12) die("Gate V2-G-sym (Model A) failed!");

            modA_ext.pass_sync(CARL_FREE, 0, 0, CARL_FLAG_RESTORE | CARL_FLAG_RESET_PREV, nullptr, avf0);
            modA_ext.pass_sync(CARL_CORRECT, 0, 0, CARL_FLAG_NO_COMMIT, &z0, avc0);
            double arep = 0.0;
            if (g_rank == 0) {
                std::vector<double> diff = avc0; carl_v2::vec_axpy(diff, -1.0, avf0);
                arep = carl_v2::vec_norm2(diff) / std::max(carl_v2::vec_norm2(avf0), 1.0);
                std::cout << "  [V2-G-rep  A] ||CORRECT(0) - FREE|| = " << std::scientific << arep << std::fixed << std::endl;
            }
            MPI_Bcast(&arep, 1, MPI_DOUBLE, 0, g_comm);
            if (arep > 1e-14) die("Gate V2-G-rep (Model A) failed!");
            modA_ext.n_free = modA_ext.n_linked = modA_ext.n_correct = 0;
            modA_ext.t_pass_total = 0.0;
        }

        // Gate G2.0: NL client idempotency + Taylor slope-2 check
        if (a_mode == "nl_client") {
            std::vector<double> gA1, gA2;
            int64_t t1 = 0, t2 = 0; double st1[NL_NSTATS], st2[NL_NSTATS];
            nlA.free_nl(0, p1, NL_FREE_FLAG_RESET_U, gA1, t1, st1);
            nlA.free_nl(0, p1, NL_FREE_FLAG_RESET_U, gA2, t2, st2);
            double idem_err = 0.0;
            if (g_rank == 0) {
                std::vector<double> diff = gA1; carl_v2::vec_axpy(diff, -1.0, gA2);
                const double nref = std::max(carl_v2::vec_norm2(gA1), 1.0);
                idem_err = carl_v2::vec_norm2(diff) / nref;
                std::cout << "  [G2.0-idem] ||FREE_NL(p) - FREE_NL(p)||_2 / ||.|| = " << std::scientific << idem_err << std::fixed << std::endl;
            }
            MPI_Bcast(&idem_err, 1, MPI_DOUBLE, 0, g_comm);
            if (idem_err > 1e-14) die("Gate G2.0 FREE_NL idempotency failed!");

            if (nlA.has_tangent) {
                double errs[5] = {};
                nlA.taylor_test(0, p1, p2, errs);
                if (g_rank == 0) {
                    std::cout << "  [G2.0-Tay ] Taylor test ||g(lam+e d)-g(lam)+e S_A d||/||S_A d||: ";
                    for (int k = 0; k < 5; ++k) std::cout << std::scientific << std::setprecision(2) << errs[k] << " ";
                    std::cout << std::fixed << std::endl;
                }
            }
        }
        // Reset pass counters so benchmarks only count production time-stepping!
        modB.n_free = modB.n_linked = modB.n_correct = 0;
        modB.t_pass_total = 0.0;
        nlA.n_free = nlA.n_tan = nlA.n_tan_blk = 0;
        nlA.t_free = nlA.t_tan = 0.0;

        if (gates_only) {
            if (g_rank == 0) std::cout << "  [CArl-V2] ALL STARTUP GATES PASSED (-ph_gates_only 1)!" << std::endl;
            carl_ph_srv_stop_model(srv, 2);
            if (a_mode == "nl_client") nlA.stop();
            if (a_mode == "v2_ext") carl_ph_srv_stop_model(srv, 1);
            return 0;
        }
    }

    // -----------------------------------------------------------------------
    //  MODE A: LINEAR V2 TIME-PH (V1 vs V2-mpmd vs V2-file, PC-0 vs PC-1)
    // -----------------------------------------------------------------------
    if (nl_mode == "linear") {
        std::vector<double> lam(static_cast<size_t>(L), 0.0), lam0(static_cast<size_t>(L), 0.0), lamm1(static_cast<size_t>(L), 0.0);
        std::vector<double> b(static_cast<size_t>(L), 0.0), b0(static_cast<size_t>(L), 0.0), bm1(static_cast<size_t>(L), 0.0);
        std::vector<double> x0(static_cast<size_t>(L), 0.0), Hx0(static_cast<size_t>(L), 0.0);
        std::vector<double> gA_free, gB_free, gB_live, gA_live;
        std::deque<std::vector<double>> W, HW; // H-orthonormal recycled Krylov space

        std::ofstream fcg, fgap;
        if (g_rank == 0) {
            fcg.open(outdir + "/ph_cg.dat");
            fcg << "# step its guess_resid final_resid H_products recycle_dim wall_s\n";
            fgap.open(outdir + "/ph_gap.dat");
            fgap.precision(10);
        }
        if (out_every > 0 && a_mode == "inproc_lin") {
            write_vec(uA, outdir + "/results/disp_A_0.petscvec");
            write_vec(vA, outdir + "/results/speed_A_0.petscvec");
        }

        long tot_cg = 0;
        PetscLogDouble t_loop0;
        PetscTime(&t_loop0);

        for (int n = 0; n < nsteps; ++n) {
            PetscLogDouble ts, te;
            PetscTime(&ts);
            const double t_next = (n + 1) * nmA.deltat;
            const int64_t free_flags = (n == 0) ? (CARL_FLAG_RESTORE | CARL_FLAG_RESET_PREV) : CARL_FLAG_NONE;

            // 1. Concurrent FREE B || FREE A
            carl_ph_pass_t passB, passA;
            modB.start_pass(CARL_FREE, n, 0, free_flags, nullptr, passB);
            if (a_mode == "v2_ext") {
                modA_ext.start_pass(CARL_FREE, n, 0, free_flags, nullptr, passA);
            } else {
                // inproc_lin FREE A
                VecCopy(uA, uAp); VecAXPY(uAp, nmA.deltat, vA); VecAXPY(uAp, (0.5 - nmA.beta) * nmA.deltat * nmA.deltat, aA);
                VecCopy(vA, vAp); VecAXPY(vAp, (1.0 - nmA.gamma) * nmA.deltat, aA);
                MatMult(KA, uAp, rA); VecScale(rA, -1.0);
                if (DA) { MatMult(DA, vAp, tA); VecAXPY(rA, -1.0, tA); }
                VecAXPY(rA, serA.at(t_next), modalA);
                KSPSolve(kspA, rA, aA);
                VecWAXPY(uA, nmA.beta * nmA.deltat * nmA.deltat, aA, uAp);
                VecWAXPY(vA, nmA.gamma * nmA.deltat, aA, vAp);
                MatMult(CA, vA, vL_tmp1);
                brL.to_host0(vL_tmp1, gA_free);
            }
            modB.wait_pass(passB, gB_free);
            if (a_mode == "v2_ext") modA_ext.wait_pass(passA, gA_free);

            // RHS b = C_A v_A^free - C_B v_B^free
            double nb = 0.0;
            if (g_rank == 0) {
                for (int32_t i = 0; i < L; ++i) b[static_cast<size_t>(i)] = gA_free[static_cast<size_t>(i)] - gB_free[static_cast<size_t>(i)];
                nb = carl_v2::vec_norm2(b);

                // Warm start + H-orthonormal Galerkin projection (0 H-products!)
                if (use_warm && n >= 2) {
                    for (int32_t i = 0; i < L; ++i) {
                        x0[static_cast<size_t>(i)]  = 2.0 * lam0[static_cast<size_t>(i)] - lamm1[static_cast<size_t>(i)];
                        Hx0[static_cast<size_t>(i)] = 2.0 * b0[static_cast<size_t>(i)]   - bm1[static_cast<size_t>(i)];
                    }
                } else if (use_warm && n == 1) {
                    x0 = lam0; Hx0 = b0;
                } else {
                    std::fill(x0.begin(), x0.end(), 0.0);
                    std::fill(Hx0.begin(), Hx0.end(), 0.0);
                }
                if (use_recycle && !W.empty()) {
                    std::vector<double> d = b;
                    carl_v2::vec_axpy(d, -1.0, Hx0);
                    for (size_t i = 0; i < W.size(); ++i) {
                        const double c = carl_v2::vec_dot(W[i], d);
                        carl_v2::vec_axpy(x0, c, W[i]);
                        carl_v2::vec_axpy(d, -c, HW[i]);
                    }
                }
                lam = x0;
            }
            MPI_Bcast(&nb, 1, MPI_DOUBLE, 0, g_comm);

            // Interface PCG (self-contained exact PCG so H-products are counted cleanly!)
            int cg_its = 0, h_prods = 0;
            double rel_r0 = 0.0, rel_rf = 0.0;
            if (nb > 0.0) {
                std::vector<double> r(static_cast<size_t>(L)), z(static_cast<size_t>(L)),
                                    p(static_cast<size_t>(L)), sA_v, hB_v, Hp(static_cast<size_t>(L));
                // True initial residual r = b - H * lam
                double nx0 = (g_rank == 0) ? carl_v2::vec_norm2(lam) : 0.0;
                MPI_Bcast(&nx0, 1, MPI_DOUBLE, 0, g_comm);
                if (nx0 > 0.0) {
                    apply_S_split(lam, sA_v, hB_v);
                    ++h_prods;
                    if (g_rank == 0) {
                        for (int32_t i = 0; i < L; ++i)
                            r[static_cast<size_t>(i)] = b[static_cast<size_t>(i)] - (sA_v[static_cast<size_t>(i)] + hB_v[static_cast<size_t>(i)]);
                    }
                } else if (g_rank == 0) {
                    r = b;
                }

                double nr = (g_rank == 0) ? carl_v2::vec_norm2(r) : 0.0;
                MPI_Bcast(&nr, 1, MPI_DOUBLE, 0, g_comm);
                rel_r0 = nr / nb;
                rel_rf = rel_r0;

                double rz_old = 0.0;
                while (rel_rf > rtol && cg_its < cg_max_it) {
                    apply_P0_inv(r, z);
                    double rz = (g_rank == 0) ? carl_v2::vec_dot(r, z) : 0.0;
                    MPI_Bcast(&rz, 1, MPI_DOUBLE, 0, g_comm);
                    if (g_rank == 0) {
                        if (cg_its == 0) p = z;
                        else {
                            const double beta_cg = rz / std::max(rz_old, 1e-300);
                            for (int32_t i = 0; i < L; ++i) p[static_cast<size_t>(i)] = z[static_cast<size_t>(i)] + beta_cg * p[static_cast<size_t>(i)];
                        }
                    }
                    apply_S_split(p, sA_v, hB_v);
                    ++h_prods; ++cg_its;
                    double pHp = 0.0;
                    if (g_rank == 0) {
                        for (int32_t i = 0; i < L; ++i) Hp[static_cast<size_t>(i)] = sA_v[static_cast<size_t>(i)] + hB_v[static_cast<size_t>(i)];
                        pHp = carl_v2::vec_dot(p, Hp);
                        const double alpha_cg = rz / std::max(pHp, 1e-300);
                        carl_v2::vec_axpy(lam, alpha_cg, p);
                        carl_v2::vec_axpy(r, -alpha_cg, Hp);
                        nr = carl_v2::vec_norm2(r);
                    }
                    MPI_Bcast(&nr, 1, MPI_DOUBLE, 0, g_comm);
                    rel_rf = nr / nb;
                    rz_old = rz;
                }

                // Append new solution increment d = lam - lam0 into H-orthonormal recycling space (scale-invariant!)
                if (use_recycle && recycle_max > 0) {
                    std::vector<double> d_inc(static_cast<size_t>(L));
                    double nd = 0.0, nlam = 0.0;
                    if (g_rank == 0) {
                        for (int32_t i = 0; i < L; ++i) d_inc[static_cast<size_t>(i)] = lam[static_cast<size_t>(i)] - lam0[static_cast<size_t>(i)];
                        nd = carl_v2::vec_norm2(d_inc);
                        nlam = carl_v2::vec_norm2(lam);
                    }
                    MPI_Bcast(&nd, 1, MPI_DOUBLE, 0, g_comm);
                    MPI_Bcast(&nlam, 1, MPI_DOUBLE, 0, g_comm);
                    if (nd > 1e-14 * std::max(nlam, 1e-300)) {
                        std::vector<double> Hd_v(static_cast<size_t>(L));
                        apply_S_split(d_inc, sA_v, hB_v);
                        ++h_prods;
                        if (g_rank == 0) {
                            for (int32_t i = 0; i < L; ++i) Hd_v[static_cast<size_t>(i)] = sA_v[static_cast<size_t>(i)] + hB_v[static_cast<size_t>(i)];
                            const double lam_b = std::abs(carl_v2::vec_dot(lam, b));
                            for (int pass = 0; pass < 2; ++pass) {
                                for (size_t i = 0; i < W.size(); ++i) {
                                    const double c = carl_v2::vec_dot(W[i], Hd_v);
                                    carl_v2::vec_axpy(d_inc, -c, W[i]);
                                    carl_v2::vec_axpy(Hd_v, -c, HW[i]);
                                }
                            }
                            const double dHd = carl_v2::vec_dot(d_inc, Hd_v);
                            if (dHd > 1e-10 * std::max(lam_b, 1e-300)) {
                                const double inv_s = 1.0 / std::sqrt(dHd);
                                carl_v2::vec_scale(d_inc, inv_s);
                                carl_v2::vec_scale(Hd_v, inv_s);
                                if (static_cast<int>(W.size()) >= recycle_max) { W.pop_front(); HW.pop_front(); }
                                W.push_back(std::move(d_inc));
                                HW.push_back(std::move(Hd_v));
                            }
                        }
                    }
                }
            }
            tot_cg += cg_its;

            // 2. Concurrent CORRECT B (+lam) || CORRECT A (-lam)
            modB.start_pass(CARL_CORRECT, n, 0, CARL_FLAG_NONE, &lam, passB);
            if (a_mode == "v2_ext") {
                std::vector<double> neg_lam(static_cast<size_t>(L));
                if (g_rank == 0) for (int32_t i = 0; i < L; ++i) neg_lam[static_cast<size_t>(i)] = -lam[static_cast<size_t>(i)];
                modA_ext.start_pass(CARL_CORRECT, n, 0, CARL_FLAG_NONE, &neg_lam, passA);
            } else {
                brL.from_host0(lam, vL_tmp1);
                MatMultTranspose(CA, vL_tmp1, tA);
                KSPSolve(kspA, tA, sA);
                VecAXPY(aA, -1.0, sA);
                VecAXPY(uA, -nmA.beta * nmA.deltat * nmA.deltat, sA);
                VecAXPY(vA, -nmA.gamma * nmA.deltat, sA);
                MatMult(CA, vA, vL_tmp1);
                brL.to_host0(vL_tmp1, gA_live);
            }
            modB.wait_pass(passB, gB_live);
            if (a_mode == "v2_ext") modA_ext.wait_pass(passA, gA_live);

            PetscTime(&te);
            if (g_rank == 0) {
                std::vector<double> gdiff = gA_live;
                carl_v2::vec_axpy(gdiff, -1.0, gB_live);
                const double ngap = carl_v2::vec_norm2(gdiff);
                const double ncav = carl_v2::vec_norm2(gA_live);
                fcg << (n + 1) << " " << cg_its << " " << std::scientific << rel_r0 << " " << rel_rf
                    << " " << h_prods << " " << W.size() << " " << std::fixed << (te - ts) << "\n" << std::flush;
                fgap << (n + 1) << " " << ngap << " " << ncav << "\n" << std::flush;
                if ((n + 1) <= 3 || (n + 1) % 25 == 0 || (n + 1) == nsteps) {
                    std::cout << "  step " << std::setw(3) << (n + 1) << "  t=" << std::fixed << std::setprecision(4) << t_next
                              << "  CG=" << std::setw(2) << cg_its << "  H_ops=" << h_prods << "  rec=" << W.size()
                              << "  gap=" << std::scientific << std::setprecision(2) << (ncav > 0 ? ngap / ncav : ngap)
                              << "  " << std::fixed << std::setprecision(3) << (te - ts) << " s" << std::endl;
                }
                lamm1 = lam0; lam0 = lam;
                bm1 = b0; b0 = b;
            }
            if (out_every > 0 && a_mode == "inproc_lin" && (((n + 1) % out_every == 0) || (n + 1) == nsteps)) {
                const int idx = (n + 1) * m;
                write_vec(uA, outdir + "/results/disp_A_" + std::to_string(idx) + ".petscvec");
                write_vec(vA, outdir + "/results/speed_A_" + std::to_string(idx) + ".petscvec");
            }
        }
        PetscLogDouble t_end;
        PetscTime(&t_end);
        if (g_rank == 0)
            std::cout << "\n[CArl-V2 LINEAR] " << nsteps << " steps in " << std::fixed << std::setprecision(2)
                      << (t_end - t_loop0) << " s | avg CG=" << (double)tot_cg / std::max<long>(nsteps, 1)
                      << " | B_LINKED=" << modB.n_linked << " (" << (double)modB.n_linked / std::max<long>(nsteps, 1)
                      << "/step)" << std::endl;
    }

    // -----------------------------------------------------------------------
    //  MODE B: NL-2 (NESTED NEWTON-SCHUR + FCG(8) + A-DEF2 RECYCLING, 0 H_B)
    // -----------------------------------------------------------------------
    else if (nl_mode == "newton_schur") {
        std::vector<double> lam(static_cast<size_t>(L), 0.0), lam_n(static_cast<size_t>(L), 0.0), lam_nm1(static_cast<size_t>(L), 0.0);
        std::vector<double> h(static_cast<size_t>(L), 0.0), h_n(static_cast<size_t>(L), 0.0), h_nm1(static_cast<size_t>(L), 0.0);
        std::vector<double> gB_free(static_cast<size_t>(L), 0.0), gB_live(static_cast<size_t>(L), 0.0), gA(static_cast<size_t>(L), 0.0);
        std::vector<double> G(static_cast<size_t>(L), 0.0);

        // Exact cross-step/cross-Newton deflation basis (W, HW = H_B W exact forever; SW = S_A W + HW updated on tag change!)
        std::vector<std::vector<double>> W, HW, SW;
        std::vector<double> E_chol;
        int64_t tag_W = -999;

        auto factor_E = [&]() {
            const int r = static_cast<int>(W.size());
            if (r == 0) { E_chol.clear(); return; }
            std::vector<double> E(static_cast<size_t>(r * r), 0.0);
            for (int i = 0; i < r; ++i)
                for (int j = 0; j <= i; ++j) {
                    const double v = carl_v2::vec_dot(W[static_cast<size_t>(i)], SW[static_cast<size_t>(j)]);
                    E[static_cast<size_t>(i * r + j)] = v;
                    E[static_cast<size_t>(j * r + i)] = v;
                }
            if (!carl_v2::chol_factor(r, E, E_chol)) {
                // Rare indefinite/degenerate basis -> drop stale basis cleanly
                W.clear(); HW.clear(); SW.clear(); E_chol.clear();
            }
        };

        auto compress_W = [&]() {
            int r = (g_rank == 0) ? static_cast<int>(W.size()) : 0;
            MPI_Bcast(&r, 1, MPI_INT, 0, g_comm);
            if (r <= recycle_max) return;
            // Compute G_S = W^T SW and G_P = W^T P_0 W (collective on g_comm)
            std::vector<std::vector<double>> PW(static_cast<size_t>(r));
            std::vector<double> dummy_w;
            for (int i = 0; i < r; ++i)
                apply_P0_mat(g_rank == 0 ? W[static_cast<size_t>(i)] : dummy_w, PW[static_cast<size_t>(i)]);
            if (g_rank == 0) {
                std::vector<double> GS(static_cast<size_t>(r * r), 0.0), GP(static_cast<size_t>(r * r), 0.0);
                for (int i = 0; i < r; ++i)
                    for (int j = 0; j <= i; ++j) {
                        const double s = carl_v2::vec_dot(W[static_cast<size_t>(i)], SW[static_cast<size_t>(j)]);
                        const double p = carl_v2::vec_dot(W[static_cast<size_t>(i)], PW[static_cast<size_t>(j)]);
                        GS[static_cast<size_t>(i * r + j)] = GS[static_cast<size_t>(j * r + i)] = s;
                        GP[static_cast<size_t>(i * r + j)] = GP[static_cast<size_t>(j * r + i)] = p;
                    }
                std::vector<double> evals;
                std::vector<std::vector<double>> Y;
                if (carl_v2::sym_gen_eig(r, GS, GP, evals, Y)) {
                    const int keep = std::min<int>((int)recycle_keep, r);
                    // Keep smallest Ritz pairs only (lambda_max(P0^-1 S) ~ 1.37 is already tight!)
                    std::vector<int> pick;
                    for (int i = 0; i < keep; ++i) pick.push_back(i);

                    std::vector<std::vector<double>> W2(pick.size(), std::vector<double>(static_cast<size_t>(L), 0.0));
                    std::vector<std::vector<double>> HW2(pick.size(), std::vector<double>(static_cast<size_t>(L), 0.0));
                    std::vector<std::vector<double>> SW2(pick.size(), std::vector<double>(static_cast<size_t>(L), 0.0));
                    for (size_t c = 0; c < pick.size(); ++c) {
                        const auto &yc = Y[static_cast<size_t>(pick[c])];
                        for (int j = 0; j < r; ++j) {
                            carl_v2::vec_axpy(W2[c],  yc[static_cast<size_t>(j)], W[static_cast<size_t>(j)]);
                            carl_v2::vec_axpy(HW2[c], yc[static_cast<size_t>(j)], HW[static_cast<size_t>(j)]);
                            carl_v2::vec_axpy(SW2[c], yc[static_cast<size_t>(j)], SW[static_cast<size_t>(j)]);
                        }
                        const double nrm = std::sqrt(std::max(carl_v2::vec_dot(W2[c], SW2[c]), 1e-30));
                        carl_v2::vec_scale(W2[c],  1.0 / nrm);
                        carl_v2::vec_scale(HW2[c], 1.0 / nrm);
                        carl_v2::vec_scale(SW2[c], 1.0 / nrm);
                    }
                    W = std::move(W2); HW = std::move(HW2); SW = std::move(SW2);
                    factor_E();
                } else {
                    // Fallback: keep newest recycle_keep columns
                    while (static_cast<int>(W.size()) > recycle_keep) {
                        W.erase(W.begin()); HW.erase(HW.begin()); SW.erase(SW.begin());
                    }
                    factor_E();
                }
            }
        };

        std::ofstream fnl, fgap;
        if (g_rank == 0) {
            fnl.open(outdir + "/nl_stats.dat");
            fnl.precision(10);
            fnl << "# step t nl_its cg_its b_linked y_soil y_bldg y_band epbar_soil epbar_bldg band_goct E_kin_A E_el_A E_hard_A D_plast_A rec_dim wall_s\n";
            fgap.open(outdir + "/ph_gap.dat");
            fgap.precision(10);
        }

        long tot_nl = 0, tot_cg = 0, tot_linked = 0, tot_fallbacks = 0;
        PetscLogDouble t_loop0;
        PetscTime(&t_loop0);

        for (int n = 0; n < nsteps; ++n) {
            PetscLogDouble ts, te;
            PetscTime(&ts);
            const double t_next = (n + 1) * nmA.deltat;
            const int64_t free_flags = (n == 0) ? (CARL_FLAG_RESTORE | CARL_FLAG_RESET_PREV) : CARL_FLAG_NONE;
            const long linked_before = modB.n_linked;

            // Warm start Lambda^0 and exact h^0 = H_B Lambda^0 (0 LINKED!)
            if (g_rank == 0) {
                if (use_warm && n >= 2) {
                    for (int32_t i = 0; i < L; ++i) {
                        lam[static_cast<size_t>(i)] = 2.0 * lam_n[static_cast<size_t>(i)] - lam_nm1[static_cast<size_t>(i)];
                        h[static_cast<size_t>(i)]   = 2.0 * h_n[static_cast<size_t>(i)]   - h_nm1[static_cast<size_t>(i)];
                    }
                } else if (use_warm && n == 1) {
                    lam = lam_n; h = h_n;
                } else {
                    std::fill(lam.begin(), lam.end(), 0.0);
                    std::fill(h.begin(), h.end(), 0.0);
                }
            }

            // 1. Concurrent B_FREE(n) || FREE_NL(n, lam^0)
            carl_ph_pass_t passB;
            modB.start_pass(CARL_FREE, n, 0, free_flags, nullptr, passB);
            int64_t tag = 0;
            double astats[NL_NSTATS] = {};
            nlA.free_nl(n, lam, (n == 0) ? NL_FREE_FLAG_RESET_U : NL_FREE_FLAG_NONE, gA, tag, astats);
            modB.wait_pass(passB, gB_free);

            double scale_D = 1.0, scale_2 = 1.0;
            if (g_rank == 0) {
                for (int32_t i = 0; i < L; ++i)
                    G[static_cast<size_t>(i)] = gB_free[static_cast<size_t>(i)] + h[static_cast<size_t>(i)] - gA[static_cast<size_t>(i)];
                scale_D = std::max({carl_v2::vec_norm_invD(gA, invD), carl_v2::vec_norm_invD(gB_free, invD), quiet_scale_D});
                scale_2 = std::max({carl_v2::vec_norm2(gA), carl_v2::vec_norm2(gB_free), quiet_scale_2});
                if (n == 0) {
                    std::cout << "  [CArl-V2 step 0] ||gA||_2=" << std::scientific << carl_v2::vec_norm2(gA)
                              << " ||gB_free||_2=" << carl_v2::vec_norm2(gB_free)
                              << " ||G||_D=" << carl_v2::vec_norm_invD(G, invD)
                              << " eps_D=" << (nl_rtol * scale_D)
                              << " ||G||_2=" << carl_v2::vec_norm2(G)
                              << " eps_2=" << (nl_rtol * scale_2) << std::fixed << std::endl;
                }
            }
            MPI_Bcast(&scale_D, 1, MPI_DOUBLE, 0, g_comm);
            MPI_Bcast(&scale_2, 1, MPI_DOUBLE, 0, g_comm);
            const double eps_D = std::max(nl_rtol * scale_D, 1e-300);
            const double eps_2 = std::max(nl_rtol * scale_2, 1e-300);

            int nl_it = 0, step_cg = 0;
            double prev_G_D = 1e300, eta = ew_eta_max;

            for (nl_it = 0; nl_it < nl_max_it; ++nl_it) {
                double nG_D = 0.0, nG_2 = 0.0;
                if (g_rank == 0) {
                    nG_D = carl_v2::vec_norm_invD(G, invD);
                    nG_2 = carl_v2::vec_norm2(G);
                }
                MPI_Bcast(&nG_D, 1, MPI_DOUBLE, 0, g_comm);
                MPI_Bcast(&nG_2, 1, MPI_DOUBLE, 0, g_comm);
                if (!std::isfinite(nG_D) || !std::isfinite(nG_2))
                    die("Non-finite interface gap G at step " + std::to_string(n + 1) + " nl_it=" + std::to_string(nl_it));
                if (nG_D <= eps_D && nG_2 <= eps_2) break;

                // Refresh SW = S_A W + HW ONLY when tangent tag changed (0 SEM3D calls!)
                int need_refresh = (use_recycle && !W.empty() && tag != tag_W) ? 1 : 0;
                MPI_Bcast(&need_refresh, 1, MPI_INT, 0, g_comm);
                if (need_refresh) {
                    std::vector<std::vector<double>> SAW;
                    nlA.apply_tangent_blk(W, SAW);
                    if (g_rank == 0) {
                        SW.resize(W.size());
                        for (size_t c = 0; c < W.size(); ++c) {
                            SW[c] = SAW[c];
                            carl_v2::vec_axpy(SW[c], 1.0, HW[c]);
                        }
                        factor_E();
                        tag_W = tag;
                    }
                }

                // Eisenstat-Walker choice 2 (scale-invariant across both norms + 1-shot elastic shortcut!)
                const double floor_eta = std::min(0.25 * eps_D / std::max(nG_D, 1e-300),
                                                  0.25 * eps_2 / std::max(nG_2, 1e-300));
                if (ew_fixed > 0.0) {
                    eta = ew_fixed;
                } else if (nl_it == 0) {
                    eta = (tag == 0) ? std::min<double>(ew_eta_max, floor_eta)
                                     : (double)ew_eta_max;
                } else {
                    const double ratio = nG_D / std::max(prev_G_D, 1e-300);
                    const double eta_A = 0.9 * ratio * ratio;
                    const double eta_S = (0.9 * eta * eta > 0.1) ? (0.9 * eta * eta) : 0.0;
                    eta = std::min<double>(ew_eta_max, std::max(eta_A, eta_S));
                }
                eta = std::max(eta, floor_eta);
                prev_G_D = nG_D;

                // Inner solve: S delta = b = -G using A-DEF2 + FCG(mmax=8) (or FGMRES fallback)
                std::vector<double> b_rhs(static_cast<size_t>(L), 0.0), delta(static_cast<size_t>(L), 0.0),
                                    h_delta(static_cast<size_t>(L), 0.0), r(static_cast<size_t>(L), 0.0);
                if (g_rank == 0) {
                    for (int32_t i = 0; i < L; ++i) b_rhs[static_cast<size_t>(i)] = -G[static_cast<size_t>(i)];
                    if (use_recycle && !W.empty() && !E_chol.empty()) {
                        const int rb = static_cast<int>(W.size());
                        std::vector<double> Wtb(static_cast<size_t>(rb)), c0;
                        for (int i = 0; i < rb; ++i) Wtb[static_cast<size_t>(i)] = carl_v2::vec_dot(W[static_cast<size_t>(i)], b_rhs);
                        carl_v2::chol_solve(rb, E_chol, Wtb, c0);
                        r = b_rhs;
                        for (int i = 0; i < rb; ++i) {
                            carl_v2::vec_axpy(delta,   c0[static_cast<size_t>(i)], W[static_cast<size_t>(i)]);
                            carl_v2::vec_axpy(h_delta, c0[static_cast<size_t>(i)], HW[static_cast<size_t>(i)]);
                            carl_v2::vec_axpy(r,      -c0[static_cast<size_t>(i)], SW[static_cast<size_t>(i)]);
                        }
                    } else {
                        r = b_rhs;
                    }
                }

                // Target residual for inner Krylov
                const double target_D = std::max(eta * nG_D, 0.25 * eps_D);
                const double target_2 = std::max(eta * nG_2, 0.25 * eps_2);

                // FCG(mmax) ring + new basis candidates
                std::deque<std::vector<double>> fcg_d, fcg_Sd;
                std::deque<double> fcg_rho;
                struct NewDir { std::vector<double> d, hB, Sd; };
                std::vector<NewDir> new_dirs;

                auto apply_ADEF2 = [&](const std::vector<double> &rin, std::vector<double> &uout) {
                    std::vector<double> z0;
                    apply_P0_inv(rin, z0);
                    if (g_rank == 0) {
                        uout = z0;
                        if (use_recycle && !W.empty() && !E_chol.empty()) {
                            const int rb = static_cast<int>(W.size());
                            std::vector<double> rhs_w(static_cast<size_t>(rb)), q;
                            for (int i = 0; i < rb; ++i)
                                rhs_w[static_cast<size_t>(i)] = carl_v2::vec_dot(W[static_cast<size_t>(i)], rin)
                                                              - carl_v2::vec_dot(SW[static_cast<size_t>(i)], z0);
                            carl_v2::chol_solve(rb, E_chol, rhs_w, q);
                            for (int i = 0; i < rb; ++i)
                                carl_v2::vec_axpy(uout, q[static_cast<size_t>(i)], W[static_cast<size_t>(i)]);
                        }
                    }
                };

                int use_fgmres = (nonsym && tag != 0) ? 1 : 0;
                if (!use_fgmres) {
                    for (int j = 0; j < cg_max_it; ++j) {
                        double nr_D = 0.0, nr_2 = 0.0;
                        if (g_rank == 0) {
                            nr_D = carl_v2::vec_norm_invD(r, invD);
                            nr_2 = carl_v2::vec_norm2(r);
                        }
                        MPI_Bcast(&nr_D, 1, MPI_DOUBLE, 0, g_comm);
                        MPI_Bcast(&nr_2, 1, MPI_DOUBLE, 0, g_comm);
                        if (nr_D <= target_D && nr_2 <= target_2) break;

                        std::vector<double> u, d, sA_v, hB_v, Sd;
                        apply_ADEF2(r, u);
                        if (g_rank == 0) {
                            d = u;
                            for (size_t i = 0; i < fcg_d.size(); ++i) {
                                const double beta_f = carl_v2::vec_dot(u, fcg_Sd[i]) / fcg_rho[i];
                                carl_v2::vec_axpy(d, -beta_f, fcg_d[i]);
                            }
                        }

                        apply_S_split(d, sA_v, hB_v);
                        ++step_cg;

                        int bad_rho = 0;
                        if (g_rank == 0) {
                            Sd = sA_v;
                            carl_v2::vec_axpy(Sd, 1.0, hB_v);
                            const double rho = carl_v2::vec_dot(d, Sd);
                            if (!std::isfinite(rho) || rho <= 1e-30 * carl_v2::vec_norm2(d) * carl_v2::vec_norm2(Sd)) {
                                bad_rho = 1;
                            } else {
                                const double alpha_f = carl_v2::vec_dot(d, r) / rho;
                                carl_v2::vec_axpy(delta,   alpha_f, d);
                                carl_v2::vec_axpy(h_delta, alpha_f, hB_v);
                                carl_v2::vec_axpy(r,      -alpha_f, Sd);

                                if (fcg_mmax > 0) {
                                    if (static_cast<int>(fcg_d.size()) >= fcg_mmax) {
                                        fcg_d.pop_front(); fcg_Sd.pop_front(); fcg_rho.pop_front();
                                    }
                                    fcg_d.push_back(d); fcg_Sd.push_back(Sd); fcg_rho.push_back(rho);
                                }
                                if (use_recycle) new_dirs.push_back({std::move(d), std::move(hB_v), std::move(Sd)});
                            }
                        }
                        MPI_Bcast(&bad_rho, 1, MPI_INT, 0, g_comm);
                        if (bad_rho) { use_fgmres = 1; ++tot_fallbacks; break; }
                    }
                }

                // D^{-1/2}-weighted FGMRES(30) for nonsymmetric/indefinite tangents (minimizes exact ||r||_{D^{-1}}!)
                if (use_fgmres) {
                    const int m_gm = std::min<int>(30, (int)cg_max_it);
                    double beta0 = (g_rank == 0) ? carl_v2::vec_norm_invD(r, invD) : 0.0;
                    MPI_Bcast(&beta0, 1, MPI_DOUBLE, 0, g_comm);
                    if (beta0 > 0.0) {
                        std::vector<std::vector<double>> V(1), Z, HZ;
                        if (g_rank == 0) {
                            V[0].resize(static_cast<size_t>(L));
                            for (int32_t i = 0; i < L; ++i)
                                V[0][static_cast<size_t>(i)] = (invSqrtD[static_cast<size_t>(i)] * r[static_cast<size_t>(i)]) / beta0;
                        }
                        std::vector<double> Hh(static_cast<size_t>((m_gm + 1) * m_gm), 0.0);
                        std::vector<double> cs(static_cast<size_t>(m_gm), 0.0), sn(static_cast<size_t>(m_gm), 0.0);
                        std::vector<double> g_gm(static_cast<size_t>(m_gm + 1), 0.0);
                        g_gm[0] = beta0;
                        int k_done = 0;
                        for (int j = 0; j < m_gm; ++j) {
                            std::vector<double> rj, zj, sA_v, hB_v, wj;
                            if (g_rank == 0) {
                                rj.resize(static_cast<size_t>(L));
                                for (int32_t i = 0; i < L; ++i)
                                    rj[static_cast<size_t>(i)] = sqrtD[static_cast<size_t>(i)] * V[static_cast<size_t>(j)][static_cast<size_t>(i)];
                            }
                            apply_ADEF2(rj, zj);
                            apply_S_split(zj, sA_v, hB_v);
                            ++step_cg;
                            double r_est = 0.0;
                            if (g_rank == 0) {
                                wj.resize(static_cast<size_t>(L));
                                for (int32_t i = 0; i < L; ++i)
                                    wj[static_cast<size_t>(i)] = invSqrtD[static_cast<size_t>(i)] * (sA_v[static_cast<size_t>(i)] + hB_v[static_cast<size_t>(i)]);
                                Z.push_back(std::move(zj)); HZ.push_back(std::move(hB_v));
                                for (int pass = 0; pass < 2; ++pass) {
                                    for (int i = 0; i <= j; ++i) {
                                        const double h_ij = carl_v2::vec_dot(wj, V[static_cast<size_t>(i)]);
                                        Hh[static_cast<size_t>(i * m_gm + j)] += h_ij;
                                        carl_v2::vec_axpy(wj, -h_ij, V[static_cast<size_t>(i)]);
                                    }
                                }
                                const double h_next = carl_v2::vec_norm2(wj);
                                Hh[static_cast<size_t>((j + 1) * m_gm + j)] = h_next;
                                if (h_next > 1e-30) carl_v2::vec_scale(wj, 1.0 / h_next);
                                V.push_back(std::move(wj));
                                // Apply previous Givens rotations
                                for (int i = 0; i < j; ++i) {
                                    const double t1 = Hh[static_cast<size_t>(i * m_gm + j)];
                                    const double t2 = Hh[static_cast<size_t>((i + 1) * m_gm + j)];
                                    Hh[static_cast<size_t>(i * m_gm + j)]       =  cs[static_cast<size_t>(i)] * t1 + sn[static_cast<size_t>(i)] * t2;
                                    Hh[static_cast<size_t>((i + 1) * m_gm + j)] = -sn[static_cast<size_t>(i)] * t1 + cs[static_cast<size_t>(i)] * t2;
                                }
                                const double a_g = Hh[static_cast<size_t>(j * m_gm + j)];
                                const double b_g = Hh[static_cast<size_t>((j + 1) * m_gm + j)];
                                const double rr  = std::hypot(a_g, b_g);
                                cs[static_cast<size_t>(j)] = (rr > 0.0) ? a_g / rr : 1.0;
                                sn[static_cast<size_t>(j)] = (rr > 0.0) ? b_g / rr : 0.0;
                                Hh[static_cast<size_t>(j * m_gm + j)] = rr;
                                Hh[static_cast<size_t>((j + 1) * m_gm + j)] = 0.0;
                                g_gm[static_cast<size_t>(j + 1)] = -sn[static_cast<size_t>(j)] * g_gm[static_cast<size_t>(j)];
                                g_gm[static_cast<size_t>(j)]     =  cs[static_cast<size_t>(j)] * g_gm[static_cast<size_t>(j)];
                                r_est = std::abs(g_gm[static_cast<size_t>(j + 1)]);
                            }
                            k_done = j + 1;
                            MPI_Bcast(&r_est, 1, MPI_DOUBLE, 0, g_comm);
                            if (r_est <= target_D) break;
                        }
                        if (g_rank == 0 && k_done > 0) {
                            std::vector<double> R_gm(static_cast<size_t>(k_done * k_done), 0.0), rhs_gm(static_cast<size_t>(k_done)), y_gm;
                            for (int i = 0; i < k_done; ++i) {
                                rhs_gm[static_cast<size_t>(i)] = g_gm[static_cast<size_t>(i)];
                                for (int j = i; j < k_done; ++j) R_gm[static_cast<size_t>(i * k_done + j)] = Hh[static_cast<size_t>(i * m_gm + j)];
                            }
                            carl_v2::utri_solve(k_done, R_gm, rhs_gm, y_gm);
                            for (int j = 0; j < k_done; ++j) {
                                carl_v2::vec_axpy(delta,   y_gm[static_cast<size_t>(j)], Z[static_cast<size_t>(j)]);
                                carl_v2::vec_axpy(h_delta, y_gm[static_cast<size_t>(j)], HZ[static_cast<size_t>(j)]);
                            }
                        }
                    }
                }

                // Append new S-orthogonalized directions into constant (W, HW) + SW (0 LINKED calls!)
                if (use_recycle && !new_dirs.empty()) {
                    if (g_rank == 0) {
                        for (auto &nd : new_dirs) {
                            const double raw_dSd = carl_v2::vec_dot(nd.d, nd.Sd);
                            if (raw_dSd <= 0.0) continue;
                            if (!W.empty() && !E_chol.empty()) {
                                const int rb = static_cast<int>(W.size());
                                std::vector<double> rhs_g(static_cast<size_t>(rb)), gam;
                                for (int i = 0; i < rb; ++i) rhs_g[static_cast<size_t>(i)] = carl_v2::vec_dot(SW[static_cast<size_t>(i)], nd.d);
                                carl_v2::chol_solve(rb, E_chol, rhs_g, gam);
                                for (int i = 0; i < rb; ++i) {
                                    carl_v2::vec_axpy(nd.d,  -gam[static_cast<size_t>(i)], W[static_cast<size_t>(i)]);
                                    carl_v2::vec_axpy(nd.hB, -gam[static_cast<size_t>(i)], HW[static_cast<size_t>(i)]);
                                    carl_v2::vec_axpy(nd.Sd, -gam[static_cast<size_t>(i)], SW[static_cast<size_t>(i)]);
                                }
                            }
                            const double dSd = carl_v2::vec_dot(nd.d, nd.Sd);
                            if (dSd > 1e-10 * raw_dSd && dSd > 1e-30) {
                                const double inv_s = 1.0 / std::sqrt(dSd);
                                carl_v2::vec_scale(nd.d,  inv_s);
                                carl_v2::vec_scale(nd.hB, inv_s);
                                carl_v2::vec_scale(nd.Sd, inv_s);
                                W.push_back(std::move(nd.d));
                                HW.push_back(std::move(nd.hB));
                                SW.push_back(std::move(nd.Sd));
                                factor_E();
                                tag_W = tag;
                            }
                        }
                    }
                    int cur_r = (g_rank == 0) ? static_cast<int>(W.size()) : 0;
                    MPI_Bcast(&cur_r, 1, MPI_INT, 0, g_comm);
                    if (cur_r > recycle_max) compress_W();
                }

                // 0-LINKED Armijo line search on 0.5 ||G||_D^2 (<= 3 halvings, FREE_NL only!)
                double step_a = 1.0;
                std::vector<double> lam_tr(static_cast<size_t>(L)), h_tr(static_cast<size_t>(L)),
                                    gA_tr(static_cast<size_t>(L)), G_tr(static_cast<size_t>(L));
                int64_t tag_tr = 0;
                double st_tr[NL_NSTATS] = {};
                for (int ls = 0; ls <= 3; ++ls) {
                    if (g_rank == 0) {
                        for (int32_t i = 0; i < L; ++i) {
                            lam_tr[static_cast<size_t>(i)] = lam[static_cast<size_t>(i)] + step_a * delta[static_cast<size_t>(i)];
                            h_tr[static_cast<size_t>(i)]   = h[static_cast<size_t>(i)]   + step_a * h_delta[static_cast<size_t>(i)];
                        }
                    }
                    nlA.free_nl(n, lam_tr, NL_FREE_FLAG_NONE, gA_tr, tag_tr, st_tr);
                    double nG_tr = 0.0;
                    if (g_rank == 0) {
                        for (int32_t i = 0; i < L; ++i)
                            G_tr[static_cast<size_t>(i)] = gB_free[static_cast<size_t>(i)] + h_tr[static_cast<size_t>(i)] - gA_tr[static_cast<size_t>(i)];
                        nG_tr = carl_v2::vec_norm_invD(G_tr, invD);
                    }
                    MPI_Bcast(&nG_tr, 1, MPI_DOUBLE, 0, g_comm);
                    if (nG_tr <= eps_D || nG_tr <= (1.0 - 1e-4 * step_a) * nG_D || ls == 3) break;
                    step_a *= 0.5;
                }
                if (g_rank == 0) { lam = lam_tr; h = h_tr; gA = gA_tr; G = G_tr; }
                tag = tag_tr;
                std::memcpy(astats, st_tr, sizeof(astats));
            }

            // 2. Finalize step: B_CORRECT(lam) + COMMIT A + live residual drift guard!
            modB.pass_sync(CARL_CORRECT, n, 0, CARL_FLAG_NONE, &lam, gB_live);
            double cstats[NL_NSTATS] = {};
            nlA.commit(n, cstats);

            PetscTime(&te);
            const long step_linked = modB.n_linked - linked_before;
            tot_nl += nl_it;
            tot_cg += step_cg;
            tot_linked += step_linked;

            if (g_rank == 0) {
                // Exact live h_exact = gB_live - gB_free -> drift check & exact warm-start history!
                std::vector<double> h_exact(static_cast<size_t>(L)), h_drift(static_cast<size_t>(L)), gdiff(static_cast<size_t>(L));
                for (int32_t i = 0; i < L; ++i) {
                    h_exact[static_cast<size_t>(i)] = gB_live[static_cast<size_t>(i)] - gB_free[static_cast<size_t>(i)];
                    h_drift[static_cast<size_t>(i)] = h_exact[static_cast<size_t>(i)] - h[static_cast<size_t>(i)];
                    gdiff[static_cast<size_t>(i)]   = gA[static_cast<size_t>(i)] - gB_live[static_cast<size_t>(i)];
                }
                const double ngap  = carl_v2::vec_norm2(gdiff);
                const double ncav  = carl_v2::vec_norm2(gA);
                const double drift = carl_v2::vec_norm_invD(h_drift, invD);

                fnl << (n + 1) << " " << t_next << " " << nl_it << " " << step_cg << " " << step_linked << " "
                    << (long)cstats[0] << " " << (long)cstats[1] << " " << (long)cstats[2] << " "
                    << cstats[3] << " " << cstats[4] << " " << cstats[5] << " "
                    << cstats[6] << " " << cstats[7] << " " << cstats[8] << " " << cstats[9] << " "
                    << W.size() << " " << (te - ts) << "\n" << std::flush;
                fgap << (n + 1) << " " << ngap << " " << ncav << "\n" << std::flush;

                if ((n + 1) <= 3 || (n + 1) % 20 == 0 || (n + 1) == nsteps) {
                    std::cout << "  step " << std::setw(3) << (n + 1) << "  t=" << std::fixed << std::setprecision(4) << t_next
                              << "  NL=" << nl_it << "  CG=" << std::setw(2) << step_cg << "  LNK=" << std::setw(2) << step_linked
                              << "  rec=" << std::setw(2) << W.size()
                              << "  yGP=" << (long)cstats[0] << "/" << (long)cstats[1]
                              << "  gap=" << std::scientific << std::setprecision(2) << (ncav > 0 ? ngap / ncav : ngap)
                              << "  drift=" << drift
                              << "  " << std::fixed << std::setprecision(3) << (te - ts) << " s" << std::endl;
                }
                lam_nm1 = lam_n; lam_n = lam;
                h_nm1 = h_n; h_n = h_exact;
            }
        }
        PetscLogDouble t_end;
        PetscTime(&t_end);
        if (g_rank == 0)
            std::cout << "\n[CArl-V2 NL-2] " << nsteps << " steps in " << std::fixed << std::setprecision(2)
                      << (t_end - t_loop0) << " s | avg NL=" << (double)tot_nl / std::max<long>(nsteps, 1)
                      << " | avg CG=" << (double)tot_cg / std::max<long>(nsteps, 1)
                      << " | avg B_LINKED=" << (double)tot_linked / std::max<long>(nsteps, 1)
                      << " | FGMRES fallbacks=" << tot_fallbacks << std::endl;
    }

    // -----------------------------------------------------------------------
    //  MODE C: NL-3 (ZERO-TANGENT BLACK-BOX IQN-ILS(q) / IQN-MVJ / AITKEN)
    // -----------------------------------------------------------------------
    else if (nl_mode == "iqn_ils" || nl_mode == "iqn_mvj" || nl_mode == "aitken") {
        // Gate G3.0: 8-step Lanczos on P0^{-1} S using ONLY ADVANCE_A FD + B_LINKED (0 tangents!)
        double omega0 = (iqn_omega0 > 0.0) ? (double)iqn_omega0 : 1.0;
        if (iqn_omega0 <= 0.0) {
            std::vector<double> z0(static_cast<size_t>(L), 0.0), gA0;
            int64_t tag0 = 0; double st0[NL_NSTATS] = {};
            nlA.free_nl(0, z0, NL_FREE_FLAG_RESET_U, gA0, tag0, st0);

            const int nlanc = 8;
            std::vector<std::vector<double>> qv(static_cast<size_t>(nlanc + 1));
            std::vector<double> Tmat(static_cast<size_t>(nlanc * nlanc), 0.0);
            if (g_rank == 0) {
                qv[0].resize(static_cast<size_t>(L));
                uint64_t st = 20261211ULL;
                for (int32_t i = 0; i < L; ++i) {
                    st = st * 6364136223846793005ULL + 1442695040888963407ULL;
                    qv[0][static_cast<size_t>(i)] = (double)((int64_t)(st >> 11)) * (1.0 / 9007199254740992.0) - 0.5;
                }
            }
            // P0-normalize qv[0]
            std::vector<double> Pq;
            apply_P0_mat(qv[0], Pq);
            if (g_rank == 0) {
                const double n0 = std::sqrt(std::max(carl_v2::vec_dot(qv[0], Pq), 1e-30));
                carl_v2::vec_scale(qv[0], 1.0 / n0);
            }

            double beta_l = 0.0;
            int actual_m = 0;
            for (int j = 0; j < nlanc; ++j) {
                // Scale-invariant FD step so ||eps_fd * qv[j]||_2 = 1e-4 (well inside linear regime & far above roundoff)
                double eps_fd = 1e-4;
                if (g_rank == 0) {
                    const double nq = carl_v2::vec_norm2(qv[static_cast<size_t>(j)]);
                    eps_fd = 1e-4 / std::max(nq, 1e-30);
                }
                MPI_Bcast(&eps_fd, 1, MPI_DOUBLE, 0, g_comm);
                std::vector<double> q_eps(static_cast<size_t>(L));
                if (g_rank == 0)
                    for (int32_t i = 0; i < L; ++i) q_eps[static_cast<size_t>(i)] = eps_fd * qv[static_cast<size_t>(j)][static_cast<size_t>(i)];

                carl_ph_pass_t passB;
                modB.start_pass(CARL_LINKED, -1, j, CARL_FLAG_NONE, &qv[static_cast<size_t>(j)], passB);
                std::vector<double> gAe, yB;
                nlA.free_nl(0, q_eps, NL_FREE_FLAG_RESET_U, gAe, tag0, st0);
                modB.wait_pass(passB, yB);

                std::vector<double> Sq(static_cast<size_t>(L)), w;
                if (g_rank == 0) {
                    for (int32_t i = 0; i < L; ++i)
                        Sq[static_cast<size_t>(i)] = (gA0[static_cast<size_t>(i)] - gAe[static_cast<size_t>(i)]) / eps_fd + yB[static_cast<size_t>(i)];
                }
                apply_P0_inv(Sq, w);
                double bnext = 0.0;
                if (g_rank == 0) {
                    const double a_j = carl_v2::vec_dot(qv[static_cast<size_t>(j)], Sq);
                    Tmat[static_cast<size_t>(j * nlanc + j)] = a_j;
                    carl_v2::vec_axpy(w, -a_j, qv[static_cast<size_t>(j)]);
                    if (j > 0) carl_v2::vec_axpy(w, -beta_l, qv[static_cast<size_t>(j - 1)]);
                }
                std::vector<double> Pw;
                apply_P0_mat(w, Pw);
                if (g_rank == 0) {
                    bnext = std::sqrt(std::max(carl_v2::vec_dot(w, Pw), 0.0));
                    actual_m = j + 1;
                    if (bnext > 1e-14 && j + 1 < nlanc) {
                        Tmat[static_cast<size_t>(j * nlanc + (j + 1))] = bnext;
                        Tmat[static_cast<size_t>((j + 1) * nlanc + j)] = bnext;
                        qv[static_cast<size_t>(j + 1)] = w;
                        carl_v2::vec_scale(qv[static_cast<size_t>(j + 1)], 1.0 / bnext);
                    }
                    beta_l = bnext;
                }
                MPI_Bcast(&bnext, 1, MPI_DOUBLE, 0, g_comm);
                if (bnext <= 1e-14) break;
            }
            if (g_rank == 0) {
                std::vector<double> Tsub(static_cast<size_t>(actual_m * actual_m));
                for (int i = 0; i < actual_m; ++i)
                    for (int j = 0; j < actual_m; ++j)
                        Tsub[static_cast<size_t>(i * actual_m + j)] = Tmat[static_cast<size_t>(i * nlanc + j)];
                const double lmax = carl_v2::sym_max_eig(actual_m, Tsub);
                omega0 = (lmax > 1.8) ? (1.0 / lmax) : 1.0;
                std::cout << "  [Gate G3.0] 8-step Lanczos lambda_max(P0^-1 S) = " << std::fixed << std::setprecision(4)
                          << lmax << " -> omega0 = " << omega0 << std::endl;
            }
            MPI_Bcast(&omega0, 1, MPI_DOUBLE, 0, g_comm);
            modB.n_linked = 0; nlA.n_free = 0;
        }

        // History containers (exact P0-inner-product preconditioned residual Gt = P0^{-1} G!)
        // In <., .>_P0, P0^{-1} S is self-adjoint -> Walker-Ni equivalence to P0-weighted GMRES!
        struct StepSecants {
            std::vector<std::vector<double>> V, Vt, W, HW; // newest-first: V=dG, Vt=P0^-1 dG, W=dLam, HW=H_B dLam
        };
        std::deque<StepSecants> q_ring;
        carl_v2::MVJModel mvj;
        int steps_since_mvj_svd = 0;

        // MVJ acts directly in preconditioned Gt-space: S_tilde^{-1}(x) = omega0 * x + Z (Y^T x), Y = Qh = P0*Qt!
        auto apply_mvj_tilde = [&](const std::vector<double> &x, std::vector<double> &y) {
            if (g_rank == 0) {
                y = x;
                carl_v2::vec_scale(y, omega0);
                mvj.add_lowrank_apply(x, y);
            }
        };

        std::vector<double> lam(static_cast<size_t>(L), 0.0), lam_n(static_cast<size_t>(L), 0.0), lam_nm1(static_cast<size_t>(L), 0.0);
        std::vector<double> h(static_cast<size_t>(L), 0.0), h_n(static_cast<size_t>(L), 0.0), h_nm1(static_cast<size_t>(L), 0.0);
        std::vector<double> gB_free(static_cast<size_t>(L), 0.0), gB_live(static_cast<size_t>(L), 0.0), gA(static_cast<size_t>(L), 0.0);
        std::vector<double> G(static_cast<size_t>(L), 0.0), Gt(static_cast<size_t>(L), 0.0);
        std::vector<double> G_prev(static_cast<size_t>(L), 0.0), Gt_prev(static_cast<size_t>(L), 0.0);
        std::vector<double> lam_prev_k(static_cast<size_t>(L), 0.0), h_prev_k(static_cast<size_t>(L), 0.0);

        std::ofstream fnl, fgap;
        if (g_rank == 0) {
            fnl.open(outdir + "/nl_stats.dat");
            fnl.precision(10);
            fnl << "# step t iqn_evals b_linked hist_cols resets y_soil y_bldg y_band epbar_soil epbar_bldg band_goct E_kin_A E_el_A E_hard_A D_plast_A wall_s\n";
            fgap.open(outdir + "/ph_gap.dat");
            fgap.precision(10);
        }

        long tot_evals = 0, tot_linked = 0, tot_resets = 0, max_evals = 0;
        bool had_reset_last = false;
        PetscLogDouble t_loop0;
        PetscTime(&t_loop0);

        for (int n = 0; n < nsteps; ++n) {
            PetscLogDouble ts, te;
            PetscTime(&ts);
            const double t_next = (n + 1) * nmA.deltat;
            const int64_t free_flags = (n == 0) ? (CARL_FLAG_RESTORE | CARL_FLAG_RESET_PREV) : CARL_FLAG_NONE;
            const long linked_before = modB.n_linked;

            // Warm start Lambda^0 (no quadratic extrapolation; fallback to lam_n after reset)
            if (g_rank == 0) {
                if (use_warm && n >= 2 && !had_reset_last) {
                    for (int32_t i = 0; i < L; ++i) {
                        lam[static_cast<size_t>(i)] = 2.0 * lam_n[static_cast<size_t>(i)] - lam_nm1[static_cast<size_t>(i)];
                        h[static_cast<size_t>(i)]   = 2.0 * h_n[static_cast<size_t>(i)]   - h_nm1[static_cast<size_t>(i)];
                    }
                } else if (use_warm && n >= 1) {
                    lam = lam_n; h = h_n;
                } else {
                    std::fill(lam.begin(), lam.end(), 0.0);
                    std::fill(h.begin(), h.end(), 0.0);
                }
            }
            had_reset_last = false;

            // 1. Concurrent B_FREE(n) (or full trial CORRECT in pure blackbox_B mode) || ADVANCE_A(n, lam^0)
            carl_ph_pass_t passB;
            if (blackbox_B) {
                if (n == 0) modB.pass_sync(CARL_FREE, n, 0, CARL_FLAG_RESTORE | CARL_FLAG_RESET_PREV, nullptr, gB_free);
                else        modB.pass_sync(CARL_FREE, n, 0, CARL_FLAG_NONE, nullptr, gB_free);
                modB.start_pass(CARL_CORRECT, n, 0, CARL_FLAG_NO_COMMIT, &lam, passB);
            } else {
                modB.start_pass(CARL_FREE, n, 0, free_flags, nullptr, passB);
            }
            int64_t tag = 0;
            double astats[NL_NSTATS] = {};
            nlA.free_nl(n, lam, (n == 0) ? NL_FREE_FLAG_RESET_U : NL_FREE_FLAG_NONE, gA, tag, astats);
            if (blackbox_B) modB.wait_pass(passB, gB_live);
            else            modB.wait_pass(passB, gB_free);

            if (g_rank == 0) {
                for (int32_t i = 0; i < L; ++i) {
                    const double gB_cur = blackbox_B ? gB_live[static_cast<size_t>(i)]
                                                     : (gB_free[static_cast<size_t>(i)] + h[static_cast<size_t>(i)]);
                    G[static_cast<size_t>(i)] = gB_cur - gA[static_cast<size_t>(i)];
                }
            }
            // Reference P0^{-1}-norm from step load (gA, gB_free) + initial Gt = P0^{-1} G
            std::vector<double> gA_t, gBf_t;
            apply_P0_inv(gA, gA_t);
            apply_P0_inv(gB_free, gBf_t);
            apply_P0_inv(G, Gt);

            double eta_ref = 1.0, scale_2 = 1.0;
            if (g_rank == 0) {
                const double eA = std::sqrt(std::max(carl_v2::vec_dot(gA, gA_t), 0.0));
                const double eB = std::sqrt(std::max(carl_v2::vec_dot(gB_free, gBf_t), 0.0));
                eta_ref = std::max({eA, eB, 1e-300});
                scale_2 = std::max({carl_v2::vec_norm2(gA), carl_v2::vec_norm2(gB_free), 1e-300});
            }
            MPI_Bcast(&eta_ref, 1, MPI_DOUBLE, 0, g_comm);
            MPI_Bcast(&scale_2, 1, MPI_DOUBLE, 0, g_comm);
            const double eps_eta = std::max(nl_rtol * eta_ref, 1e-300);
            const double eps_2   = std::max(nl_rtol * scale_2, 1e-300);
            const double qr_floor = 100.0 * sigma_noise * eta_ref;

            StepSecants cur_step;
            int n_evals = 1;
            int step_resets = 0, stag_cnt = 0;
            int last_cols = 0;
            double prev_eta = 1e300;
            double aitken_w = omega0;
            std::vector<double> aitken_prev_p;

            for (int k = 0; k < iqn_max_it; ++k) {
                double cur_eta = 0.0, nG_2 = 0.0;
                if (g_rank == 0) {
                    cur_eta = std::sqrt(std::max(carl_v2::vec_dot(Gt, G), 0.0));
                    nG_2    = carl_v2::vec_norm2(G);
                }
                MPI_Bcast(&cur_eta, 1, MPI_DOUBLE, 0, g_comm);
                MPI_Bcast(&nG_2, 1, MPI_DOUBLE, 0, g_comm);
                if (cur_eta <= eps_eta && nG_2 <= 10.0 * eps_2) break;

                // Append within-step secant (newest-first!)
                if (k > 0) {
                    if (cur_eta > 0.95 * prev_eta) ++stag_cnt;
                    else stag_cnt = 0;

                    if (g_rank == 0) {
                        std::vector<double> vi(static_cast<size_t>(L)), vti(static_cast<size_t>(L)),
                                            wi(static_cast<size_t>(L)), hwi(static_cast<size_t>(L));
                        for (int32_t i = 0; i < L; ++i) {
                            vi[static_cast<size_t>(i)]  = G[static_cast<size_t>(i)]   - G_prev[static_cast<size_t>(i)];
                            vti[static_cast<size_t>(i)] = Gt[static_cast<size_t>(i)]  - Gt_prev[static_cast<size_t>(i)];
                            wi[static_cast<size_t>(i)]  = lam[static_cast<size_t>(i)] - lam_prev_k[static_cast<size_t>(i)];
                            hwi[static_cast<size_t>(i)] = h[static_cast<size_t>(i)]   - h_prev_k[static_cast<size_t>(i)];
                        }
                        cur_step.V.insert(cur_step.V.begin(),   std::move(vi));
                        cur_step.Vt.insert(cur_step.Vt.begin(), std::move(vti));
                        cur_step.W.insert(cur_step.W.begin(),   std::move(wi));
                        cur_step.HW.insert(cur_step.HW.begin(), std::move(hwi));
                    }

                    // Safeguards on stagnation
                    if (stag_cnt == 3 && nl_mode == "iqn_ils" && !q_ring.empty()) {
                        q_ring.clear(); ++step_resets; ++tot_resets; had_reset_last = true;
                    } else if (stag_cnt >= 6) {
                        cur_step.V.clear(); cur_step.Vt.clear(); cur_step.W.clear(); cur_step.HW.clear();
                        q_ring.clear(); mvj.clear();
                        stag_cnt = 0; ++step_resets; ++tot_resets; had_reset_last = true;
                    }
                }
                prev_eta = cur_eta;

                std::vector<double> dlam(static_cast<size_t>(L), 0.0), p_B(static_cast<size_t>(L), 0.0), h_sec(static_cast<size_t>(L), 0.0);

                if (nl_mode == "aitken") {
                    if (g_rank == 0) {
                        if (k > 0 && !aitken_prev_p.empty()) {
                            std::vector<double> dp(static_cast<size_t>(L));
                            for (int32_t i = 0; i < L; ++i) dp[static_cast<size_t>(i)] = Gt[static_cast<size_t>(i)] - aitken_prev_p[static_cast<size_t>(i)];
                            const double denom = carl_v2::vec_dot(dp, dp);
                            if (denom > 1e-300) {
                                aitken_w = -aitken_w * carl_v2::vec_dot(aitken_prev_p, dp) / denom;
                                aitken_w = std::max(0.05, std::min(1.5, aitken_w));
                            }
                        } else {
                            aitken_w = omega0;
                        }
                        aitken_prev_p = Gt;
                        for (int32_t i = 0; i < L; ++i) {
                            p_B[static_cast<size_t>(i)]  = aitken_w * Gt[static_cast<size_t>(i)];
                            dlam[static_cast<size_t>(i)] = -p_B[static_cast<size_t>(i)];
                        }
                    }
                } else if (nl_mode == "iqn_ils") {
                    // Exact P0-inner-product IQN-ILS (Walker-Ni P0-weighted GMRES equivalence, 0 extra P0 solves!)
                    if (g_rank == 0) {
                        std::vector<std::vector<double>> V_all, Vt_all, Qt, Qh;
                        std::vector<const std::vector<double>*> W_all, HW_all;
                        for (size_t i = 0; i < cur_step.V.size(); ++i) {
                            V_all.push_back(cur_step.V[i]); Vt_all.push_back(cur_step.Vt[i]);
                            W_all.push_back(&cur_step.W[i]); HW_all.push_back(&cur_step.HW[i]);
                        }
                        for (const auto &ps : q_ring) {
                            for (size_t i = 0; i < ps.V.size(); ++i) {
                                V_all.push_back(ps.V[i]); Vt_all.push_back(ps.Vt[i]);
                                W_all.push_back(&ps.W[i]); HW_all.push_back(&ps.HW[i]);
                            }
                        }
                        std::vector<double> U, alpha_q;
                        std::vector<int> kept;
                        carl_v2::qr2_filter_P0(V_all, Vt_all, iqn_eps_qr, qr_floor, (int)iqn_cmax, Qt, Qh, U, kept);
                        last_cols = static_cast<int>(Qt.size());
                        std::vector<double> r_perp = Gt;
                        if (last_cols > 0) {
                            std::vector<double> c(static_cast<size_t>(last_cols));
                            for (int j = 0; j < last_cols; ++j)
                                c[static_cast<size_t>(j)] = 0.5 * (carl_v2::vec_dot(Qt[static_cast<size_t>(j)], G)
                                                                 + carl_v2::vec_dot(Qh[static_cast<size_t>(j)], Gt));
                            carl_v2::utri_solve(last_cols, U, c, alpha_q);
                            for (int j = 0; j < last_cols; ++j)
                                carl_v2::vec_axpy(r_perp, -c[static_cast<size_t>(j)], Qt[static_cast<size_t>(j)]);
                        }
                        for (int32_t i = 0; i < L; ++i) {
                            p_B[static_cast<size_t>(i)]  = omega0 * r_perp[static_cast<size_t>(i)];
                            dlam[static_cast<size_t>(i)] = -p_B[static_cast<size_t>(i)];
                        }
                        for (int j = 0; j < last_cols; ++j) {
                            const double aj = alpha_q[static_cast<size_t>(j)];
                            carl_v2::vec_axpy(dlam,  -aj, *W_all[static_cast<size_t>(kept[static_cast<size_t>(j)])]);
                            carl_v2::vec_axpy(h_sec, -aj, *HW_all[static_cast<size_t>(kept[static_cast<size_t>(j)])]);
                        }
                    }
                } else { // iqn_mvj in P0-inner product
                    if (g_rank == 0) {
                        std::vector<std::vector<double>> Qt, Qh;
                        std::vector<double> U, alpha_q;
                        std::vector<int> kept;
                        carl_v2::qr2_filter_P0(cur_step.V, cur_step.Vt, iqn_eps_qr, qr_floor, (int)iqn_cmax, Qt, Qh, U, kept);
                        const int nq = static_cast<int>(Qt.size());
                        last_cols = nq + mvj.rank();
                        std::vector<double> r_perp = Gt;
                        if (nq > 0) {
                            std::vector<double> c(static_cast<size_t>(nq));
                            for (int j = 0; j < nq; ++j)
                                c[static_cast<size_t>(j)] = 0.5 * (carl_v2::vec_dot(Qt[static_cast<size_t>(j)], G)
                                                                 + carl_v2::vec_dot(Qh[static_cast<size_t>(j)], Gt));
                            carl_v2::utri_solve(nq, U, c, alpha_q);
                            for (int j = 0; j < nq; ++j)
                                carl_v2::vec_axpy(r_perp, -c[static_cast<size_t>(j)], Qt[static_cast<size_t>(j)]);
                        }
                        apply_mvj_tilde(r_perp, p_B);
                        for (int32_t i = 0; i < L; ++i) dlam[static_cast<size_t>(i)] = -p_B[static_cast<size_t>(i)];
                        for (int j = 0; j < nq; ++j) {
                            const double aj = alpha_q[static_cast<size_t>(j)];
                            carl_v2::vec_axpy(dlam,  -aj, cur_step.W[static_cast<size_t>(kept[static_cast<size_t>(j)])]);
                            carl_v2::vec_axpy(h_sec, -aj, cur_step.HW[static_cast<size_t>(kept[static_cast<size_t>(j)])]);
                        }
                    }
                }

                // Save previous iterate and compute Lambda^{k+1} = Lambda^k + dlam
                if (g_rank == 0) {
                    G_prev = G; Gt_prev = Gt; lam_prev_k = lam; h_prev_k = h;
                    carl_v2::vec_axpy(lam, 1.0, dlam);
                }

                // CONCURRENT evaluation: ADVANCE_A(n, lam^{k+1}) [CPU] || B_LINKED(p_B) [GPU]!
                std::vector<double> yB;
                if (blackbox_B) {
                    modB.start_pass(CARL_CORRECT, n, k + 1, CARL_FLAG_NO_COMMIT, &lam, passB);
                } else {
                    modB.start_pass(CARL_LINKED, n, k + 1, CARL_FLAG_NONE, &p_B, passB);
                }
                nlA.free_nl(n, lam, NL_FREE_FLAG_NONE, gA, tag, astats);
                if (blackbox_B) modB.wait_pass(passB, gB_live);
                else            modB.wait_pass(passB, yB);
                ++n_evals;

                if (g_rank == 0) {
                    if (blackbox_B) {
                        for (int32_t i = 0; i < L; ++i)
                            G[static_cast<size_t>(i)] = gB_live[static_cast<size_t>(i)] - gA[static_cast<size_t>(i)];
                    } else {
                        for (int32_t i = 0; i < L; ++i) {
                            h[static_cast<size_t>(i)] += h_sec[static_cast<size_t>(i)] - yB[static_cast<size_t>(i)];
                            G[static_cast<size_t>(i)]  = gB_free[static_cast<size_t>(i)] + h[static_cast<size_t>(i)] - gA[static_cast<size_t>(i)];
                        }
                    }
                }
                apply_P0_inv(G, Gt);
            }

            // Commit step: B_CORRECT(lam) + COMMIT A
            modB.pass_sync(CARL_CORRECT, n, 0, CARL_FLAG_NONE, &lam, gB_live);
            double cstats[NL_NSTATS] = {};
            nlA.commit(n, cstats);

            // Update history (q-ring for ILS, factored RS-SVD update for MVJ in P0-inner product)
            if (nl_mode == "iqn_ils" && iqn_q > 0 && g_rank == 0 && !cur_step.V.empty()) {
                q_ring.push_front(std::move(cur_step));
                while (static_cast<int>(q_ring.size()) > iqn_q) q_ring.pop_back();
            } else if (nl_mode == "iqn_mvj" && g_rank == 0 && !cur_step.V.empty()) {
                std::vector<std::vector<double>> Qt, Qh;
                std::vector<double> U;
                std::vector<int> kept;
                carl_v2::qr2_filter_P0(cur_step.V, cur_step.Vt, iqn_eps_qr, qr_floor, (int)iqn_cmax, Qt, Qh, U, kept);
                const int nq = static_cast<int>(kept.size());
                if (nq > 0) {
                    std::vector<std::vector<double>> W_eff(static_cast<size_t>(nq));
                    for (int j = 0; j < nq; ++j) {
                        std::vector<double> sinv_v;
                        apply_mvj_tilde(cur_step.Vt[static_cast<size_t>(kept[static_cast<size_t>(j)])], sinv_v);
                        W_eff[static_cast<size_t>(j)] = cur_step.W[static_cast<size_t>(kept[static_cast<size_t>(j)])];
                        carl_v2::vec_axpy(W_eff[static_cast<size_t>(j)], -1.0, sinv_v);
                    }
                    mvj.append_secant_update_P0(W_eff, Qh, U);
                    ++steps_since_mvj_svd;
                    if (steps_since_mvj_svd >= mvj_restart || mvj.rank() > mvj_rmax) {
                        mvj.compress(1e-3, (int)mvj_rmax);
                        steps_since_mvj_svd = 0;
                    }
                }
            }

            PetscTime(&te);
            const long step_linked = modB.n_linked - linked_before;
            tot_evals += n_evals;
            tot_linked += step_linked;
            if (n_evals > max_evals) max_evals = n_evals;

            if (g_rank == 0) {
                std::vector<double> h_exact(static_cast<size_t>(L)), gdiff(static_cast<size_t>(L));
                for (int32_t i = 0; i < L; ++i) {
                    h_exact[static_cast<size_t>(i)] = gB_live[static_cast<size_t>(i)] - gB_free[static_cast<size_t>(i)];
                    gdiff[static_cast<size_t>(i)]   = gA[static_cast<size_t>(i)] - gB_live[static_cast<size_t>(i)];
                }
                const double ngap = carl_v2::vec_norm2(gdiff);
                const double ncav = carl_v2::vec_norm2(gA);

                fnl << (n + 1) << " " << t_next << " " << n_evals << " " << step_linked << " " << last_cols << " " << step_resets << " "
                    << (long)cstats[0] << " " << (long)cstats[1] << " " << (long)cstats[2] << " "
                    << cstats[3] << " " << cstats[4] << " " << cstats[5] << " "
                    << cstats[6] << " " << cstats[7] << " " << cstats[8] << " " << cstats[9] << " "
                    << (te - ts) << "\n" << std::flush;
                fgap << (n + 1) << " " << ngap << " " << ncav << "\n" << std::flush;

                if ((n + 1) <= 3 || (n + 1) % 20 == 0 || (n + 1) == nsteps) {
                    std::cout << "  step " << std::setw(3) << (n + 1) << "  t=" << std::fixed << std::setprecision(4) << t_next
                              << "  eval=" << std::setw(2) << n_evals << "  LNK=" << std::setw(2) << step_linked
                              << "  cols=" << std::setw(2) << last_cols
                              << "  yGP=" << (long)cstats[0] << "/" << (long)cstats[1]
                              << "  gap=" << std::scientific << std::setprecision(2) << (ncav > 0 ? ngap / ncav : ngap)
                              << "  " << std::fixed << std::setprecision(3) << (te - ts) << " s" << std::endl;
                }
                lam_nm1 = lam_n; lam_n = lam;
                h_nm1 = h_n; h_n = h_exact;
            }
        }
        PetscLogDouble t_end;
        PetscTime(&t_end);
        if (g_rank == 0)
            std::cout << "\n[CArl-V2 NL-3 " << nl_mode << "] " << nsteps << " steps in " << std::fixed << std::setprecision(2)
                      << (t_end - t_loop0) << " s | avg evals=" << (double)tot_evals / std::max<long>(nsteps, 1)
                      << " (max=" << max_evals << ") | avg B_LINKED=" << (double)tot_linked / std::max<long>(nsteps, 1)
                      << " | resets=" << tot_resets << std::endl;
    } else {
        die("unknown -ph_nl mode: " + nl_mode + " (use linear, newton_schur, iqn_ils, iqn_mvj, or aitken)");
    }

    // Shutdown connected external models cleanly
    carl_ph_srv_stop_model(srv, 2);
    if (a_mode == "nl_client") nlA.stop();
    if (a_mode == "v2_ext")    carl_ph_srv_stop_model(srv, 1);

    modB.destroy();
    if (a_mode == "v2_ext") modA_ext.destroy();
    brL.destroy();
    if (kspP0) KSPDestroy(&kspP0);
    if (kspP0_seq) KSPDestroy(&kspP0_seq);
    if (P0_seq) MatDestroy(&P0_seq);
    if (vseq_r) VecDestroy(&vseq_r);
    if (vseq_z) VecDestroy(&vseq_z);
    if (kspA)  KSPDestroy(&kspA);
    if (dinv_jac) VecDestroy(&dinv_jac);
    for (Mat *M : {&CA, &CB, &CC, &P0, &MtA, &KA, &DA}) if (*M) MatDestroy(M);
    for (Vec *v : {&vL_proto, &vL_tmp1, &vL_tmp2, &modalA, &uA, &vA, &aA, &uAp, &vAp, &rA, &tA, &sA}) if (*v) VecDestroy(v);
    return 0;
}

int main(int argc, char **argv) {
    MPI_Init(&argc, &argv);

    // Parse -ph_transport before splitting world (default "mpmd")
    std::string transport = "mpmd";
    for (int i = 1; i + 1 < argc; ++i) {
        if (std::strcmp(argv[i], "-ph_transport") == 0) {
            transport = argv[i + 1];
            break;
        }
    }

    MPI_Comm carl_comm = MPI_COMM_NULL;
    carl_ph_srv_t *srv = nullptr;
    if (carl_ph_srv_open(MPI_COMM_WORLD, transport.c_str(), &carl_comm, &srv) != 0) {
        std::cerr << "[CArl-V2] ERROR: carl_ph_srv_open failed for transport=" << transport << std::endl;
        MPI_Abort(MPI_COMM_WORLD, 50);
    }

    int rc = run_v2(argc, argv, carl_comm, srv, transport);

    MPI_Barrier(carl_comm);
    carl_ph_srv_close(&srv);
    MPI_Finalize();
    return rc;
}
