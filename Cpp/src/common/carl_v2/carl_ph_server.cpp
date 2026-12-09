#include "carl_ph_server.h"

#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <string>
#include <sys/stat.h>
#include <time.h>
#include <unistd.h>
#include <vector>

namespace {

enum { XP_MPMD = 1, XP_FILE = 2 };

enum {
    TAG_H0_INFO  = 101,
    TAG_H0_CFG   = 102,
    TAG_H0_ALPHA = 103,
    TAG_H0_BOXES = 104,
    TAG_H2_CNT   = 110,
    TAG_H2_DATA  = 111,
    TAG_H5_NB    = 120,
    TAG_H5_IDX   = 121,
    TAG_H5_W     = 122,
    TAG_FORCE    = 200,
    TAG_VEL      = 300
};

struct CarlCand {
    int32_t idx;
    int32_t pad;
    double  x, y, z;
    double  inv_mult;
    double  mx, my, mz;
};

static void sleep_us(long us) {
    struct timespec ts;
    ts.tv_sec  = us / 1000000L;
    ts.tv_nsec = (us % 1000000L) * 1000L;
    nanosleep(&ts, nullptr);
}

static void wait_for_file(const std::string &path) {
    struct stat st;
    long polls = 0;
    while (stat(path.c_str(), &st) != 0) {
        sleep_us(polls < 200 ? 50 : 200);
        ++polls;
    }
}

static int mkdir_p_cpp(const std::string &path) {
    std::string cur;
    for (size_t i = 0; i <= path.size(); ++i) {
        if (i == path.size() || (path[i] == '/' && i > 0)) {
            cur = path.substr(0, i);
            if (!cur.empty() && ::mkdir(cur.c_str(), 0755) != 0 && errno != EEXIST) return -1;
        }
    }
    return 0;
}

static int write_atomic_cpp(const std::string &path, const void *buf, size_t nbytes) {
    std::string tmp = path + ".tmp." + std::to_string((long)getpid());
    int fd = ::open(tmp.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644);
    if (fd < 0) return -1;
    const unsigned char *p = static_cast<const unsigned char *>(buf);
    size_t rem = nbytes;
    while (rem > 0) {
        ssize_t w = ::write(fd, p, rem);
        if (w < 0) {
            if (errno == EINTR) continue;
            ::close(fd);
            ::unlink(tmp.c_str());
            return -1;
        }
        p   += static_cast<size_t>(w);
        rem -= static_cast<size_t>(w);
    }
    ::fsync(fd);
    ::close(fd);
    if (::rename(tmp.c_str(), path.c_str()) != 0) {
        ::unlink(tmp.c_str());
        return -1;
    }
    return 0;
}

/* ------------------------------ Minimal 3D KD-Tree ------------------------------ */
struct KDTree3D {
    struct Node {
        int    axis = 0;
        int64_t gid = -1;
        double pt[3] = {0, 0, 0};
        int    left = -1, right = -1;
    };
    std::vector<Node> nodes;

    void build(int64_t N, const double *X) {
        nodes.clear();
        nodes.reserve(static_cast<size_t>(N));
        std::vector<int64_t> ids(static_cast<size_t>(N));
        std::iota(ids.begin(), ids.end(), 0);
        build_rec(ids, 0, static_cast<int64_t>(N), 0, X);
    }

    int build_rec(std::vector<int64_t> &ids, int64_t lo, int64_t hi, int depth, const double *X) {
        if (lo >= hi) return -1;
        const int axis = depth % 3;
        const int64_t mid = lo + (hi - lo) / 2;
        std::nth_element(ids.begin() + lo, ids.begin() + mid, ids.begin() + hi,
                         [&](int64_t a, int64_t b) {
                             return X[3 * a + axis] < X[3 * b + axis];
                         });
        const int my_idx = static_cast<int>(nodes.size());
        Node nd;
        nd.axis  = axis;
        nd.gid   = ids[static_cast<size_t>(mid)];
        nd.pt[0] = X[3 * nd.gid + 0];
        nd.pt[1] = X[3 * nd.gid + 1];
        nd.pt[2] = X[3 * nd.gid + 2];
        nodes.push_back(nd);
        const int l = build_rec(ids, lo, mid, depth + 1, X);
        const int r = build_rec(ids, mid + 1, hi, depth + 1, X);
        nodes[static_cast<size_t>(my_idx)].left  = l;
        nodes[static_cast<size_t>(my_idx)].right = r;
        return my_idx;
    }

    void nearest(const double q[3], int64_t &best_g, double &best_d2) const {
        best_g  = -1;
        best_d2 = std::numeric_limits<double>::infinity();
        if (!nodes.empty()) search_rec(0, q, best_g, best_d2);
    }

    void search_rec(int u, const double q[3], int64_t &best_g, double &best_d2) const {
        if (u < 0) return;
        const Node &nd = nodes[static_cast<size_t>(u)];
        const double dx = q[0] - nd.pt[0];
        const double dy = q[1] - nd.pt[1];
        const double dz = q[2] - nd.pt[2];
        const double d2 = dx * dx + dy * dy + dz * dz;
        if (d2 < best_d2) {
            best_d2 = d2;
            best_g  = nd.gid;
        }
        const double diff = q[nd.axis] - nd.pt[nd.axis];
        const int first  = (diff < 0.0) ? nd.left  : nd.right;
        const int second = (diff < 0.0) ? nd.right : nd.left;
        search_rec(first, q, best_g, best_d2);
        if (diff * diff < best_d2) {
            search_rec(second, q, best_g, best_d2);
        }
    }
};

struct RankMap {
    int                 rank = 0;
    std::vector<int32_t> idx;    /* local host index, sorted ascending */
    std::vector<int64_t> perm_g; /* C_B node index g in [0, NB) */
    std::vector<double>  w;      /* partition-of-unity weight */
    std::vector<double>  sbuf;   /* 3*nb send buffer */
    std::vector<double>  rbuf;   /* 3*nb recv buffer */
};

struct ModelState {
    int                   model_id = 0;
    MPI_Comm              inter_comm = MPI_COMM_NULL;
    std::string           spool_dir;
    int                   host_size = 0;
    int64_t               NB = 0;
    int32_t               nsub = 1;
    int64_t               seq = 0;
    bool                  band_ready = false;

    std::vector<RankMap>  rmaps;      /* size host_size (only populated on carl rank 0) */
    std::vector<int>      active_ranks;
    std::vector<MPI_Request> pending_reqs;
    int64_t               tot_copies = 0;
    std::vector<double>   file_buf;   /* contiguous [3*tot_copies] for file mode */
};

} // namespace

struct carl_ph_srv {
    int                        xport = XP_MPMD;
    MPI_Comm                   world = MPI_COMM_NULL;
    MPI_Comm                   carl_comm = MPI_COMM_NULL;
    int                        crank = 0;
    int                        csize = 1;
    std::string                spool_root;
    std::map<int, ModelState>  models;
};

static void srv_die(MPI_Comm world, const std::string &msg) {
    std::cerr << "\n[carl_ph_srv] FATAL ERROR: " << msg << std::endl;
    MPI_Abort(world, 31);
}

int carl_ph_srv_open(MPI_Comm world, const char *transport,
                     MPI_Comm *carl_comm_out, carl_ph_srv_t **srv_out) {
    if (!carl_comm_out || !srv_out) return -1;
    auto *s = new carl_ph_srv();
    s->world = world;

    std::string tr = (transport && transport[0] != '\0') ? std::string(transport) : std::string("mpmd");
    if (tr == "mpmd") {
        s->xport = XP_MPMD;
    } else if (tr.rfind("file:", 0) == 0) {
        s->xport = XP_FILE;
        s->spool_root = tr.substr(5);
    } else {
        delete s;
        return -2;
    }

    if (s->xport == XP_MPMD) {
        int wrank = 0, wsize = 1;
        MPI_Comm_rank(world, &wrank);
        MPI_Comm_size(world, &wsize);
        int my_color = 0;
        std::vector<int> all_colors(static_cast<size_t>(wsize), -1);
        MPI_Allgather(&my_color, 1, MPI_INT, all_colors.data(), 1, MPI_INT, world);

        MPI_Comm_split(world, my_color, wrank, &s->carl_comm);
        MPI_Comm_rank(s->carl_comm, &s->crank);
        MPI_Comm_size(s->carl_comm, &s->csize);

        // Discover all distinct remote colors > 0 in ascending order and build intercomms
        std::map<int, int> leaders;
        for (int r = 0; r < wsize; ++r) {
            if (all_colors[static_cast<size_t>(r)] > 0) {
                int col = all_colors[static_cast<size_t>(r)];
                if (leaders.find(col) == leaders.end()) leaders[col] = r;
            }
        }
        for (const auto &kv : leaders) {
            const int mid = kv.first;
            const int ldr = kv.second;
            ModelState ms;
            ms.model_id = mid;
            MPI_Intercomm_create(s->carl_comm, 0, world, ldr, 0xCA20 + mid, &ms.inter_comm);
            MPI_Comm_remote_size(ms.inter_comm, &ms.host_size);
            s->models[mid] = std::move(ms);
        }
    } else {
        MPI_Comm_dup(world, &s->carl_comm);
        MPI_Comm_rank(s->carl_comm, &s->crank);
        MPI_Comm_size(s->carl_comm, &s->csize);
        if (s->crank == 0) mkdir_p_cpp(s->spool_root);
        MPI_Barrier(s->carl_comm);
    }

    *carl_comm_out = s->carl_comm;
    *srv_out       = s;
    return 0;
}

int carl_ph_srv_has_model(const carl_ph_srv_t *srv, int model_id) {
    if (!srv) return 0;
    if (srv->xport == XP_FILE) return 1;
    return (srv->models.find(model_id) != srv->models.end()) ? 1 : 0;
}

MPI_Comm carl_ph_srv_intercomm(const carl_ph_srv_t *srv, int model_id) {
    if (!srv) return MPI_COMM_NULL;
    auto it = srv->models.find(model_id);
    if (it == srv->models.end()) return MPI_COMM_NULL;
    return it->second.inter_comm;
}

int carl_ph_srv_band(carl_ph_srv_t *srv, int model_id, int64_t NB, const double *XB,
                     double tau, int32_t nsub, const double *alpha, double dT,
                     double *MB_out, int *has_mass_out) {
    if (!srv || NB <= 0 || nsub < 1 || !alpha) return -1;
    if (tau <= 0.0) tau = 1e-5;

    if (srv->xport == XP_FILE && srv->models.find(model_id) == srv->models.end()) {
        ModelState ms;
        ms.model_id  = model_id;
        ms.spool_dir = srv->spool_root + "/m" + std::to_string(model_id);
        if (srv->crank == 0) mkdir_p_cpp(ms.spool_dir);
        srv->models[model_id] = std::move(ms);
    }

    auto it = srv->models.find(model_id);
    if (it == srv->models.end()) srv_die(srv->world, "model_id " + std::to_string(model_id) + " not connected");
    ModelState &ms = it->second;
    ms.NB   = NB;
    ms.nsub = nsub;

    int has_mass = 0;
    std::vector<double> MB_local(static_cast<size_t>(3 * NB), 0.0);

    if (srv->crank == 0) {
        if (!XB) srv_die(srv->world, "XB is NULL on carl rank 0");

        // Tight bounding box of XB
        double box[6] = {
            std::numeric_limits<double>::infinity(),
            std::numeric_limits<double>::infinity(),
            std::numeric_limits<double>::infinity(),
            -std::numeric_limits<double>::infinity(),
            -std::numeric_limits<double>::infinity(),
            -std::numeric_limits<double>::infinity()
        };
        for (int64_t g = 0; g < NB; ++g) {
            for (int c = 0; c < 3; ++c) {
                const double v = XB[3 * g + c];
                if (v < box[c])     box[c]     = v;
                if (v > box[3 + c]) box[3 + c] = v;
            }
        }

        // H0: receive host info, verify dt, send cfg/alpha/box
        int64_t hinfo[6] = {0, 0, 0, 0, 0, 0};
        double dt_host = 0.0;
        const int32_t cfg[2] = {nsub, 1};

        if (srv->xport == XP_MPMD) {
            MPI_Recv(hinfo, 6, MPI_INT64_T, 0, TAG_H0_INFO, ms.inter_comm, MPI_STATUS_IGNORE);
            MPI_Recv(&dt_host, 1, MPI_DOUBLE, 0, TAG_H0_INFO + 1, ms.inter_comm, MPI_STATUS_IGNORE);
            MPI_Send(const_cast<int32_t *>(cfg), 2, MPI_INT32_T, 0, TAG_H0_CFG, ms.inter_comm);
            MPI_Send(&tau, 1, MPI_DOUBLE, 0, TAG_H0_CFG + 1, ms.inter_comm);
            MPI_Send(const_cast<double *>(alpha), nsub, MPI_DOUBLE, 0, TAG_H0_ALPHA, ms.inter_comm);
            MPI_Send(box, 6, MPI_DOUBLE, 0, TAG_H0_BOXES, ms.inter_comm);
        } else {
            const std::string p_info = ms.spool_dir + "/h0_host.bin";
            const std::string p_cfg  = ms.spool_dir + "/h0_cfg.bin";
            wait_for_file(p_info);
            struct { int64_t hinfo[6]; double dt; } msg;
            FILE *fp = std::fopen(p_info.c_str(), "rb");
            if (!fp || std::fread(&msg, sizeof(msg), 1, fp) != 1)
                srv_die(srv->world, "cannot read " + p_info);
            std::fclose(fp);
            std::memcpy(hinfo, msg.hinfo, sizeof(hinfo));
            dt_host = msg.dt;
            ms.host_size = static_cast<int>(hinfo[2]);

            std::vector<unsigned char> buf(2 * sizeof(int32_t) + (1 + nsub + 6) * sizeof(double));
            unsigned char *p = buf.data();
            std::memcpy(p, cfg, sizeof(cfg)); p += sizeof(cfg);
            std::memcpy(p, &tau, sizeof(double)); p += sizeof(double);
            std::memcpy(p, alpha, static_cast<size_t>(nsub) * sizeof(double)); p += static_cast<size_t>(nsub) * sizeof(double);
            std::memcpy(p, box, sizeof(box));
            if (write_atomic_cpp(p_cfg, buf.data(), buf.size()) != 0)
                srv_die(srv->world, "failed writing " + p_cfg);
        }

        if (hinfo[0] != CARL_PH_API_VERSION)
            srv_die(srv->world, "API version mismatch: host=" + std::to_string(hinfo[0]));
        if (hinfo[1] != model_id)
            srv_die(srv->world, "model_id mismatch: expected " + std::to_string(model_id) + ", got " + std::to_string(hinfo[1]));
        const int hsize = static_cast<int>(hinfo[2]);
        ms.host_size = hsize;
        const int weights_mode = static_cast<int>(hinfo[3]);
        has_mass = static_cast<int>(hinfo[4]);

        if (dT > 0.0 && std::abs(static_cast<double>(nsub) * dt_host - dT) > 1e-12 * dT) {
            std::ostringstream oss;
            oss << "nsub*dt_host (" << nsub << "*" << dt_host << "=" << nsub * dt_host
                << ") != dT (" << dT << ")";
            srv_die(srv->world, oss.str());
        }

        // H2: gather candidates from all host ranks
        std::vector<std::vector<CarlCand>> rank_cands(static_cast<size_t>(hsize));
        if (srv->xport == XP_MPMD) {
            for (int r = 0; r < hsize; ++r) {
                int64_t nc = 0;
                MPI_Recv(&nc, 1, MPI_INT64_T, r, TAG_H2_CNT, ms.inter_comm, MPI_STATUS_IGNORE);
                if (nc > 0) {
                    rank_cands[static_cast<size_t>(r)].resize(static_cast<size_t>(nc));
                    MPI_Recv(rank_cands[static_cast<size_t>(r)].data(),
                             static_cast<int>(nc * static_cast<int64_t>(sizeof(CarlCand))),
                             MPI_BYTE, r, TAG_H2_DATA, ms.inter_comm, MPI_STATUS_IGNORE);
                }
            }
        } else {
            const std::string p_c = ms.spool_dir + "/h2_cand.bin";
            wait_for_file(p_c);
            FILE *fp = std::fopen(p_c.c_str(), "rb");
            if (!fp) srv_die(srv->world, "cannot open " + p_c);
            int64_t hs_file = 0;
            if (std::fread(&hs_file, sizeof(int64_t), 1, fp) != 1 || hs_file != hsize)
                srv_die(srv->world, "h2_cand.bin host_size mismatch");
            std::vector<int64_t> all_nc(static_cast<size_t>(hsize), 0);
            if (std::fread(all_nc.data(), sizeof(int64_t), static_cast<size_t>(hsize), fp) != static_cast<size_t>(hsize))
                srv_die(srv->world, "h2_cand.bin truncated counts");
            for (int r = 0; r < hsize; ++r) {
                const int64_t nc = all_nc[static_cast<size_t>(r)];
                if (nc > 0) {
                    rank_cands[static_cast<size_t>(r)].resize(static_cast<size_t>(nc));
                    if (std::fread(rank_cands[static_cast<size_t>(r)].data(), sizeof(CarlCand),
                                   static_cast<size_t>(nc), fp) != static_cast<size_t>(nc))
                        srv_die(srv->world, "h2_cand.bin truncated data");
                }
            }
            std::fclose(fp);
        }

        // H3: KD-tree match against XB (in exact C_B column order)
        KDTree3D kdt;
        kdt.build(NB, XB);

        struct CopyEntry {
            int     rank;
            int32_t idx;
            double  inv_mult;
            double  m[3];
            double  w;
        };
        std::vector<std::vector<CopyEntry>> copies(static_cast<size_t>(NB));

        double max_match_err = 0.0;
        for (int r = 0; r < hsize; ++r) {
            for (const CarlCand &e : rank_cands[static_cast<size_t>(r)]) {
                const double q[3] = {e.x, e.y, e.z};
                int64_t g = -1;
                double d2 = 0.0;
                kdt.nearest(q, g, d2);
                if (g < 0) continue;
                const double dx = std::abs(e.x - XB[3 * g + 0]);
                const double dy = std::abs(e.y - XB[3 * g + 1]);
                const double dz = std::abs(e.z - XB[3 * g + 2]);
                const double linf = std::max({dx, dy, dz});
                if (linf <= tau) {
                    if (linf > max_match_err) max_match_err = linf;
                    CopyEntry ce;
                    ce.rank     = r;
                    ce.idx      = e.idx;
                    ce.inv_mult = e.inv_mult;
                    ce.m[0]     = e.mx;
                    ce.m[1]     = e.my;
                    ce.m[2]     = e.mz;
                    ce.w        = 0.0;
                    copies[static_cast<size_t>(g)].push_back(ce);
                }
            }
        }

        // H3 Fatal Checks C1..C5 (Gate V2-G-map)
        double max_mass_rel = 0.0;
        double max_sumw_err = 0.0;
        int64_t tot_copies  = 0;

        for (int64_t g = 0; g < NB; ++g) {
            auto &Eg = copies[static_cast<size_t>(g)];
            // C1: non-empty
            if (Eg.empty()) {
                std::ostringstream oss;
                oss << "[V2-G-map C1 FAIL] model=" << model_id << " band node g=" << g
                    << " (" << XB[3*g] << "," << XB[3*g+1] << "," << XB[3*g+2]
                    << ") has NO matching host node within tau=" << tau;
                srv_die(srv->world, oss.str());
            }
            // Sort by rank ascending so min rank is Eg[0]
            std::sort(Eg.begin(), Eg.end(), [](const CopyEntry &a, const CopyEntry &b) {
                return a.rank < b.rank;
            });

            // C3: distinct ranks (catches split nodes on same rank)
            for (size_t k = 1; k < Eg.size(); ++k) {
                if (Eg[k].rank == Eg[k - 1].rank) {
                    std::ostringstream oss;
                    oss << "[V2-G-map C3 FAIL] model=" << model_id << " band node g=" << g
                        << " matched twice on rank " << Eg[k].rank;
                    srv_die(srv->world, oss.str());
                }
            }

            // C2: |E_g| == round(1 / inv_mult)
            const int mult_g = static_cast<int>(Eg.size());
            for (const auto &ce : Eg) {
                const int exp_m = (ce.inv_mult > 0.0) ? static_cast<int>(std::llround(1.0 / ce.inv_mult)) : -1;
                if (exp_m != mult_g) {
                    std::ostringstream oss;
                    oss << "[V2-G-map C2 FAIL] model=" << model_id << " band node g=" << g
                        << " |E_g|=" << mult_g << " != round(1/mu)=" << exp_m
                        << " on rank " << ce.rank;
                    srv_die(srv->world, oss.str());
                }
            }

            // C4: mass consistency across copies
            if (has_mass) {
                for (int c = 0; c < 3; ++c) {
                    const double m0 = Eg[0].m[c];
                    MB_local[static_cast<size_t>(3 * g + c)] = m0;
                    for (size_t k = 1; k < Eg.size(); ++k) {
                        const double rel = std::abs(Eg[k].m[c] - m0) / std::max(std::abs(m0), 1e-30);
                        if (rel > max_mass_rel) max_mass_rel = rel;
                        if (rel > 1e-13) {
                            std::ostringstream oss;
                            oss << "[V2-G-map C4 FAIL] model=" << model_id << " band node g=" << g
                                << " mass mismatch rel=" << rel << " between rank "
                                << Eg[0].rank << " and " << Eg[k].rank;
                            srv_die(srv->world, oss.str());
                        }
                    }
                }
            }

            // Assign weights & C5: partition of unity
            double sumw = 0.0;
            for (size_t k = 0; k < Eg.size(); ++k) {
                if (weights_mode == CARL_W_OWNER) {
                    Eg[k].w = (k == 0) ? 1.0 : 0.0;
                } else {
                    Eg[k].w = Eg[k].inv_mult;
                }
                sumw += Eg[k].w;
            }
            const double werr = std::abs(sumw - 1.0);
            if (werr > max_sumw_err) max_sumw_err = werr;
            if ((weights_mode == CARL_W_OWNER && werr != 0.0) ||
                (weights_mode == CARL_W_INVMULT && werr > 1e-14)) {
                std::ostringstream oss;
                oss << "[V2-G-map C5 FAIL] model=" << model_id << " band node g=" << g
                    << " sum(w)=" << sumw;
                srv_die(srv->world, oss.str());
            }
            tot_copies += static_cast<int64_t>(Eg.size());
        }

        // H4: Build per-rank sorted maps (sorted by local host idx ascending for coalesced GPU access)
        ms.rmaps.clear();
        ms.rmaps.resize(static_cast<size_t>(hsize));
        ms.active_ranks.clear();
        ms.tot_copies = tot_copies;

        struct TmpRow { int32_t idx; int64_t g; double w; };
        std::vector<std::vector<TmpRow>> by_rank(static_cast<size_t>(hsize));
        for (int64_t g = 0; g < NB; ++g) {
            for (const auto &ce : copies[static_cast<size_t>(g)]) {
                by_rank[static_cast<size_t>(ce.rank)].push_back({ce.idx, g, ce.w});
            }
        }
        for (int r = 0; r < hsize; ++r) {
            auto &rows = by_rank[static_cast<size_t>(r)];
            std::sort(rows.begin(), rows.end(), [](const TmpRow &a, const TmpRow &b) {
                return a.idx < b.idx;
            });
            RankMap &rm = ms.rmaps[static_cast<size_t>(r)];
            rm.rank = r;
            const size_t nr = rows.size();
            rm.idx.resize(nr);
            rm.perm_g.resize(nr);
            rm.w.resize(nr);
            rm.sbuf.resize(3 * nr, 0.0);
            rm.rbuf.resize(3 * nr, 0.0);
            for (size_t k = 0; k < nr; ++k) {
                rm.idx[k]    = rows[k].idx;
                rm.perm_g[k] = rows[k].g;
                rm.w[k]      = rows[k].w;
            }
            if (nr > 0) ms.active_ranks.push_back(r);
        }

        // H5: Send maps to host
        if (srv->xport == XP_MPMD) {
            for (int r = 0; r < hsize; ++r) {
                const RankMap &rm = ms.rmaps[static_cast<size_t>(r)];
                int64_t nb_r = static_cast<int64_t>(rm.idx.size());
                MPI_Send(&nb_r, 1, MPI_INT64_T, r, TAG_H5_NB, ms.inter_comm);
                if (nb_r > 0) {
                    MPI_Send(const_cast<int32_t *>(rm.idx.data()), static_cast<int>(nb_r),
                             MPI_INT32_T, r, TAG_H5_IDX, ms.inter_comm);
                    MPI_Send(const_cast<double *>(rm.w.data()), static_cast<int>(nb_r),
                             MPI_DOUBLE, r, TAG_H5_W, ms.inter_comm);
                }
            }
        } else {
            ms.file_buf.resize(static_cast<size_t>(std::max<int64_t>(1, 3 * tot_copies)), 0.0);
            const std::string p_m = ms.spool_dir + "/h5_map.bin";
            const std::string p_t = p_m + ".tmp";
            FILE *fp = std::fopen(p_t.c_str(), "wb");
            if (!fp) srv_die(srv->world, "cannot write " + p_t);
            std::vector<int64_t> all_nb(static_cast<size_t>(hsize));
            for (int r = 0; r < hsize; ++r) all_nb[static_cast<size_t>(r)] = static_cast<int64_t>(ms.rmaps[static_cast<size_t>(r)].idx.size());
            std::fwrite(all_nb.data(), sizeof(int64_t), static_cast<size_t>(hsize), fp);
            for (int r = 0; r < hsize; ++r) {
                const auto &rm = ms.rmaps[static_cast<size_t>(r)];
                if (!rm.idx.empty()) std::fwrite(rm.idx.data(), sizeof(int32_t), rm.idx.size(), fp);
            }
            for (int r = 0; r < hsize; ++r) {
                const auto &rm = ms.rmaps[static_cast<size_t>(r)];
                if (!rm.w.empty()) std::fwrite(rm.w.data(), sizeof(double), rm.w.size(), fp);
            }
            std::fflush(fp); ::fsync(fileno(fp)); std::fclose(fp);
            ::rename(p_t.c_str(), p_m.c_str());
        }

        std::cout << "  [V2-G-map] PASS model=" << model_id
                  << " (" << (srv->xport == XP_MPMD ? "mpmd" : "file") << ")"
                  << " NB=" << NB << " host_ranks=" << hsize
                  << " active_ranks=" << ms.active_ranks.size()
                  << " total_copies=" << tot_copies
                  << " dt_host=" << dt_host << " nsub=" << nsub
                  << " weights=" << (weights_mode == CARL_W_OWNER ? "OWNER" : "INVMULT")
                  << " max_xyz_err=" << std::scientific << std::setprecision(2) << max_match_err
                  << " max_mass_rel=" << max_mass_rel
                  << " max_sumw_err=" << max_sumw_err << std::fixed << std::endl;
    }

    // Broadcast has_mass and MB_out to all carl_comm ranks
    MPI_Bcast(&has_mass, 1, MPI_INT, 0, srv->carl_comm);
    if (has_mass_out) *has_mass_out = has_mass;
    if (MB_out) {
        if (has_mass) {
            MPI_Bcast(MB_local.data(), static_cast<int>(3 * NB), MPI_DOUBLE, 0, srv->carl_comm);
            std::memcpy(MB_out, MB_local.data(), static_cast<size_t>(3 * NB) * sizeof(double));
        } else {
            std::memset(MB_out, 0, static_cast<size_t>(3 * NB) * sizeof(double));
        }
    }

    ms.band_ready = true;
    return 0;
}

int carl_ph_srv_start_pass(carl_ph_srv_t *srv, int model_id, int mode,
                           int64_t n_macro, int32_t k_iter, int64_t flags,
                           const double *fB_in, double *vB_out,
                           carl_ph_pass_t *pass) {
    if (!srv || !pass) return -1;
    auto it = srv->models.find(model_id);
    if (it == srv->models.end() || !it->second.band_ready) return -2;
    ModelState &ms = it->second;

    ++ms.seq;
    pass->model_id = model_id;
    pass->mode     = mode;
    pass->seq      = ms.seq;
    pass->vB_out   = vB_out;

    int64_t hdr[5] = {mode, n_macro, k_iter, ms.seq, flags};

    if (srv->xport == XP_MPMD) {
        // Intercommunicator broadcast: carl rank 0 is MPI_ROOT, other carl ranks are MPI_PROC_NULL
        const int root = (srv->crank == 0) ? MPI_ROOT : MPI_PROC_NULL;
        MPI_Bcast(hdr, 5, MPI_INT64_T, root, ms.inter_comm);

        if (srv->crank == 0) {
            ms.pending_reqs.clear();
            const bool send_f = (mode == CARL_LINKED || mode == CARL_CORRECT);
            ms.pending_reqs.reserve(ms.active_ranks.size() * (send_f ? 2 : 1));
            const int ftag = TAG_FORCE + static_cast<int>(ms.seq & 0x3FFF);
            const int vtag = TAG_VEL   + static_cast<int>(ms.seq & 0x3FFF);

            for (int r : ms.active_ranks) {
                RankMap &rm = ms.rmaps[static_cast<size_t>(r)];
                const size_t nr = rm.idx.size();
                if (send_f) {
                    for (size_t k = 0; k < nr; ++k) {
                        const int64_t g = rm.perm_g[k];
                        rm.sbuf[3 * k + 0] = fB_in[3 * g + 0];
                        rm.sbuf[3 * k + 1] = fB_in[3 * g + 1];
                        rm.sbuf[3 * k + 2] = fB_in[3 * g + 2];
                    }
                    MPI_Request sreq;
                    MPI_Isend(rm.sbuf.data(), static_cast<int>(3 * nr), MPI_DOUBLE, r, ftag, ms.inter_comm, &sreq);
                    ms.pending_reqs.push_back(sreq);
                }
                MPI_Request rreq;
                MPI_Irecv(rm.rbuf.data(), static_cast<int>(3 * nr), MPI_DOUBLE, r, vtag, ms.inter_comm, &rreq);
                ms.pending_reqs.push_back(rreq);
            }
        }
    } else if (srv->xport == XP_FILE) {
        if (srv->crank == 0) {
            if (mode == CARL_LINKED || mode == CARL_CORRECT) {
                // Pack contiguous f.<seq>.bin in host-rank order matching MPI-IO offsets
                size_t pos = 0;
                for (int r = 0; r < ms.host_size; ++r) {
                    const RankMap &rm = ms.rmaps[static_cast<size_t>(r)];
                    for (size_t k = 0; k < rm.perm_g.size(); ++k) {
                        const int64_t g = rm.perm_g[k];
                        ms.file_buf[pos++] = fB_in[3 * g + 0];
                        ms.file_buf[pos++] = fB_in[3 * g + 1];
                        ms.file_buf[pos++] = fB_in[3 * g + 2];
                    }
                }
                const std::string fpath = ms.spool_dir + "/f." + std::to_string(ms.seq) + ".bin";
                if (write_atomic_cpp(fpath, ms.file_buf.data(), pos * sizeof(double)) != 0)
                    srv_die(srv->world, "failed writing " + fpath);
            }
            const std::string rpath = ms.spool_dir + "/req." + std::to_string(ms.seq);
            if (write_atomic_cpp(rpath, hdr, sizeof(hdr)) != 0)
                srv_die(srv->world, "failed writing " + rpath);
        }
    }
    return 0;
}

int carl_ph_srv_wait_pass(carl_ph_srv_t *srv, carl_ph_pass_t *pass) {
    if (!srv || !pass) return -1;
    auto it = srv->models.find(pass->model_id);
    if (it == srv->models.end()) return -2;
    ModelState &ms = it->second;

    if (srv->crank == 0) {
        if (srv->xport == XP_MPMD) {
            if (!ms.pending_reqs.empty()) {
                MPI_Waitall(static_cast<int>(ms.pending_reqs.size()), ms.pending_reqs.data(), MPI_STATUSES_IGNORE);
                ms.pending_reqs.clear();
            }
            if (pass->vB_out) {
                std::memset(pass->vB_out, 0, static_cast<size_t>(3 * ms.NB) * sizeof(double));
                // Deterministic reduction in fixed (r ascending, k ascending) order
                for (int r : ms.active_ranks) {
                    const RankMap &rm = ms.rmaps[static_cast<size_t>(r)];
                    const size_t nr = rm.perm_g.size();
                    for (size_t k = 0; k < nr; ++k) {
                        const int64_t g = rm.perm_g[k];
                        pass->vB_out[3 * g + 0] += rm.rbuf[3 * k + 0];
                        pass->vB_out[3 * g + 1] += rm.rbuf[3 * k + 1];
                        pass->vB_out[3 * g + 2] += rm.rbuf[3 * k + 2];
                    }
                }
            }
        } else if (srv->xport == XP_FILE) {
            const std::string dpath = ms.spool_dir + "/done." + std::to_string(pass->seq);
            const std::string vpath = ms.spool_dir + "/v." + std::to_string(pass->seq) + ".bin";
            const std::string fpath = ms.spool_dir + "/f." + std::to_string(pass->seq) + ".bin";
            const std::string rpath = ms.spool_dir + "/req." + std::to_string(pass->seq);
            wait_for_file(dpath);
            if (pass->vB_out && ms.tot_copies > 0) {
                FILE *fp = std::fopen(vpath.c_str(), "rb");
                if (!fp) srv_die(srv->world, "cannot open " + vpath);
                if (std::fread(ms.file_buf.data(), sizeof(double),
                               static_cast<size_t>(3 * ms.tot_copies), fp) != static_cast<size_t>(3 * ms.tot_copies))
                    srv_die(srv->world, "truncated " + vpath);
                std::fclose(fp);

                std::memset(pass->vB_out, 0, static_cast<size_t>(3 * ms.NB) * sizeof(double));
                size_t pos = 0;
                for (int r = 0; r < ms.host_size; ++r) {
                    const RankMap &rm = ms.rmaps[static_cast<size_t>(r)];
                    for (size_t k = 0; k < rm.perm_g.size(); ++k) {
                        const int64_t g = rm.perm_g[k];
                        pass->vB_out[3 * g + 0] += ms.file_buf[pos++];
                        pass->vB_out[3 * g + 1] += ms.file_buf[pos++];
                        pass->vB_out[3 * g + 2] += ms.file_buf[pos++];
                    }
                }
            }
            // Cleanup consumed spool files so spool directory stays O(1) size
            ::unlink(rpath.c_str());
            ::unlink(fpath.c_str());
            ::unlink(vpath.c_str());
            ::unlink(dpath.c_str());
        }
    }
    return 0;
}

int carl_ph_srv_pass(carl_ph_srv_t *srv, int model_id, int mode,
                     int64_t n_macro, int32_t k_iter, int64_t flags,
                     const double *fB_in, double *vB_out) {
    carl_ph_pass_t pass;
    int rc = carl_ph_srv_start_pass(srv, model_id, mode, n_macro, k_iter, flags, fB_in, vB_out, &pass);
    if (rc != 0) return rc;
    return carl_ph_srv_wait_pass(srv, &pass);
}

int carl_ph_srv_stop_model(carl_ph_srv_t *srv, int model_id) {
    if (!srv) return -1;
    auto it = srv->models.find(model_id);
    if (it == srv->models.end()) return 0;
    ModelState &ms = it->second;
    ++ms.seq;
    int64_t hdr[5] = {CARL_STOP, 0, 0, ms.seq, 0};
    if (srv->xport == XP_MPMD) {
        const int root = (srv->crank == 0) ? MPI_ROOT : MPI_PROC_NULL;
        MPI_Bcast(hdr, 5, MPI_INT64_T, root, ms.inter_comm);
    } else if (srv->xport == XP_FILE && srv->crank == 0) {
        const std::string rpath = ms.spool_dir + "/req." + std::to_string(ms.seq);
        write_atomic_cpp(rpath, hdr, sizeof(hdr));
    }
    return 0;
}

int carl_ph_srv_close(carl_ph_srv_t **srv_ptr) {
    if (!srv_ptr || !*srv_ptr) return 0;
    carl_ph_srv_t *s = *srv_ptr;
    for (auto &kv : s->models) {
        if (kv.second.inter_comm != MPI_COMM_NULL) MPI_Comm_free(&kv.second.inter_comm);
    }
    if (s->carl_comm != MPI_COMM_NULL) MPI_Comm_free(&s->carl_comm);
    delete s;
    *srv_ptr = nullptr;
    return 0;
}
