#define _POSIX_C_SOURCE 200809L
#include "carl_ph_client.h"

#include <errno.h>
#include <fcntl.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <time.h>
#include <unistd.h>

int carl_probe_mode = CARL_OFF;

enum { XP_NONE = 0, XP_MPMD = 1, XP_FILE = 2 };

/* Wire protocol tags on intercommunicator (CArl color=0 <-> Model color=model_id) */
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

/* Packed candidate export struct (POD, 64 bytes) */
typedef struct {
    int32_t idx;
    int32_t pad;
    double  x, y, z;
    double  inv_mult;
    double  mx, my, mz;
} carl_cand_t;

struct carl_ph {
    int      xport;
    int      model_id;
    MPI_Comm world;
    MPI_Comm host_comm;
    MPI_Comm inter_comm;
    int      hrank;
    int      hsize;

    char     spool_dir[1024];
    int64_t  file_offset_nodes; /* sum_{q < hrank} nb_q for MPI-IO file mode */

    int64_t  it_begin;
    int64_t  it_end;
    int64_t  it0;

    int64_t  nn;
    int64_t  s_node;
    int64_t  s_comp;
    int32_t  force_sign;
    int32_t  nsub;
    int64_t  nb;

    int32_t *idx;
    double  *w;
    double  *alpha;

    /* Bound row buffers (owned by caller in Fortran or allocated internally for C host helpers) */
    double  *fb_h;
    double  *vb_h;
    double  *fb_d;
    double  *vb_d;
    double  *fb_prev_h; /* used by C host helper only; Fortran keeps its own device-resident fb_prev */
    int      use_gpu_mpi;

    /* Pass state machine */
    int      in_pass;
    int32_t  sub;
    int64_t  cur_seq;
    int64_t  cur_flags;
    int      last_mode;
};

/* ------------------------------ POSIX atomic file helpers ------------------------------ */
static void sleep_us(long us) {
    struct timespec ts;
    ts.tv_sec  = us / 1000000L;
    ts.tv_nsec = (us % 1000000L) * 1000L;
    nanosleep(&ts, NULL);
}

static int wait_for_file(const char *path) {
    struct stat st;
    long polls = 0;
    while (stat(path, &st) != 0) {
        sleep_us(polls < 200 ? 50 : 200);
        ++polls;
    }
    return 0;
}

static int write_atomic(const char *path, const void *buf, size_t nbytes) {
    char tmp[1152];
    snprintf(tmp, sizeof(tmp), "%s.tmp.%d", path, (int)getpid());
    int fd = open(tmp, O_WRONLY | O_CREAT | O_TRUNC, 0644);
    if (fd < 0) return -1;
    const unsigned char *p = (const unsigned char *)buf;
    size_t rem = nbytes;
    while (rem > 0) {
        ssize_t w = write(fd, p, rem);
        if (w < 0) {
            if (errno == EINTR) continue;
            close(fd);
            unlink(tmp);
            return -1;
        }
        p += (size_t)w;
        rem -= (size_t)w;
    }
    fsync(fd);
    close(fd);
    if (rename(tmp, path) != 0) {
        unlink(tmp);
        return -1;
    }
    return 0;
}

static int read_exact(const char *path, void *buf, size_t nbytes) {
    FILE *fp = fopen(path, "rb");
    if (!fp) return -1;
    size_t got = fread(buf, 1, nbytes, fp);
    fclose(fp);
    return (got == nbytes) ? 0 : -1;
}

static int mkdir_p_c(const char *path) {
    char tmp[1024];
    size_t len = strlen(path);
    if (len == 0 || len >= sizeof(tmp)) return -1;
    memcpy(tmp, path, len + 1);
    for (size_t i = 1; i <= len; ++i) {
        if (tmp[i] == '/' || tmp[i] == '\0') {
            char saved = tmp[i];
            tmp[i] = '\0';
            if (mkdir(tmp, 0755) != 0 && errno != EEXIST) return -1;
            tmp[i] = saved;
        }
    }
    return 0;
}

/* ------------------------------ transport primitives ------------------------------ */
static int xp_send_vb(carl_ph_t *c) {
    if (c->xport == XP_MPMD) {
        if (c->nb > 0) {
            void *ptr = c->use_gpu_mpi ? (void *)c->vb_d : (void *)c->vb_h;
            int tag = TAG_VEL + (int)(c->cur_seq & 0x3FFF);
            MPI_Send(ptr, (int)(3 * c->nb), MPI_DOUBLE, 0, tag, c->inter_comm);
        }
        return 0;
    }
    if (c->xport == XP_FILE) {
        char vpath[1152], vtmp[1152], dpath[1152];
        snprintf(vpath, sizeof(vpath), "%s/v.%lld.bin", c->spool_dir, (long long)c->cur_seq);
        snprintf(vtmp,  sizeof(vtmp),  "%s/v.%lld.bin.tmp", c->spool_dir, (long long)c->cur_seq);
        snprintf(dpath, sizeof(dpath), "%s/done.%lld", c->spool_dir, (long long)c->cur_seq);
        MPI_File fh;
        MPI_File_open(c->host_comm, vtmp, MPI_MODE_CREATE | MPI_MODE_WRONLY, MPI_INFO_NULL, &fh);
        MPI_Offset off = (MPI_Offset)(c->file_offset_nodes * 3 * (int64_t)sizeof(double));
        MPI_File_write_at_all(fh, off, c->vb_h, (int)(3 * c->nb), MPI_DOUBLE, MPI_STATUS_IGNORE);
        MPI_File_sync(fh);
        MPI_File_close(&fh);
        MPI_Barrier(c->host_comm);
        if (c->hrank == 0) {
            rename(vtmp, vpath);
            int64_t seq = c->cur_seq;
            write_atomic(dpath, &seq, sizeof(seq));
        }
        MPI_Barrier(c->host_comm);
        return 0;
    }
    return 0;
}

static int xp_recv_hdr(carl_ph_t *c, int64_t hdr[5]) {
    if (c->xport == XP_MPMD) {
        MPI_Bcast(hdr, 5, MPI_INT64_T, 0, c->inter_comm);
        return 0;
    }
    if (c->xport == XP_FILE) {
        int64_t next_seq = c->cur_seq + 1;
        if (c->hrank == 0) {
            char rpath[1152];
            snprintf(rpath, sizeof(rpath), "%s/req.%lld", c->spool_dir, (long long)next_seq);
            wait_for_file(rpath);
            if (read_exact(rpath, hdr, 5 * sizeof(int64_t)) != 0) {
                fprintf(stderr, "[carl_ph_client] ERROR reading %s\n", rpath);
                MPI_Abort(c->world, 21);
            }
        }
        MPI_Bcast(hdr, 5, MPI_INT64_T, 0, c->host_comm);
        return 0;
    }
    return 0;
}

static int xp_recv_fb(carl_ph_t *c) {
    if (c->xport == XP_MPMD) {
        if (c->nb > 0) {
            void *ptr = c->use_gpu_mpi ? (void *)c->fb_d : (void *)c->fb_h;
            int tag = TAG_FORCE + (int)(c->cur_seq & 0x3FFF);
            MPI_Recv(ptr, (int)(3 * c->nb), MPI_DOUBLE, 0, tag, c->inter_comm, MPI_STATUS_IGNORE);
        }
        return 0;
    }
    if (c->xport == XP_FILE) {
        char fpath[1152];
        snprintf(fpath, sizeof(fpath), "%s/f.%lld.bin", c->spool_dir, (long long)c->cur_seq);
        MPI_File fh;
        MPI_File_open(c->host_comm, fpath, MPI_MODE_RDONLY, MPI_INFO_NULL, &fh);
        MPI_Offset off = (MPI_Offset)(c->file_offset_nodes * 3 * (int64_t)sizeof(double));
        MPI_File_read_at_all(fh, off, c->fb_h, (int)(3 * c->nb), MPI_DOUBLE, MPI_STATUS_IGNORE);
        MPI_File_close(&fh);
        return 0;
    }
    return 0;
}

/* ------------------------------ public API ------------------------------ */
int carl_ph_init(MPI_Comm world, const char *transport, int model_id,
                 MPI_Comm *host_comm, carl_ph_t **cl_out) {
    if (!host_comm || !cl_out) return -1;
    carl_ph_t *c = (carl_ph_t *)calloc(1, sizeof(carl_ph_t));
    if (!c) return -2;

    const char *tr = (transport && transport[0] != '\0') ? transport : getenv("CARL_PH_TRANSPORT");
    if (!tr || tr[0] == '\0' || strcmp(tr, "none") == 0) {
        c->xport = XP_NONE;
    } else if (strcmp(tr, "mpmd") == 0) {
        c->xport = XP_MPMD;
    } else if (strncmp(tr, "file:", 5) == 0) {
        c->xport = XP_FILE;
        snprintf(c->spool_dir, sizeof(c->spool_dir), "%s/m%d", tr + 5, model_id);
    } else {
        fprintf(stderr, "[carl_ph_client] ERROR: unknown transport '%s'\n", tr);
        free(c);
        return -3;
    }

    c->model_id   = model_id;
    c->world      = world;
    c->inter_comm = MPI_COMM_NULL;
    c->cur_seq    = 0;
    c->last_mode  = CARL_OFF;
    c->nsub       = 1;
    c->force_sign = 1;
    carl_probe_mode = CARL_OFF;

    if (c->xport == XP_MPMD) {
        int wrank = 0, wsize = 1;
        MPI_Comm_rank(world, &wrank);
        MPI_Comm_size(world, &wsize);

        int my_color = model_id;
        int *all_colors = (int *)malloc((size_t)wsize * sizeof(int));
        MPI_Allgather(&my_color, 1, MPI_INT, all_colors, 1, MPI_INT, world);

        int carl_leader = -1;
        for (int r = 0; r < wsize; ++r) {
            if (all_colors[r] == 0) { carl_leader = r; break; }
        }
        free(all_colors);
        if (carl_leader < 0) {
            fprintf(stderr, "[carl_ph_client] ERROR: no CArl server (color 0) in MPI_COMM_WORLD\n");
            free(c);
            return -4;
        }

        MPI_Comm_split(world, my_color, wrank, &c->host_comm);
        MPI_Intercomm_create(c->host_comm, 0, world, carl_leader, 0xCA20 + model_id, &c->inter_comm);
    } else {
        MPI_Comm_dup(world, &c->host_comm);
        if (c->xport == XP_FILE) {
            int hr = 0;
            MPI_Comm_rank(c->host_comm, &hr);
            if (hr == 0) mkdir_p_c(c->spool_dir);
            MPI_Barrier(c->host_comm);
        }
    }

    MPI_Comm_rank(c->host_comm, &c->hrank);
    MPI_Comm_size(c->host_comm, &c->hsize);

    *host_comm = c->host_comm;
    *cl_out    = c;
    return 0;
}

int carl_ph_init_f(MPI_Fint world, const char *transport, int model_id,
                   MPI_Fint *host_comm, carl_ph_t **cl) {
    MPI_Comm cw = MPI_Comm_f2c(world);
    MPI_Comm ch = MPI_COMM_NULL;
    int rc = carl_ph_init(cw, transport, model_id, &ch, cl);
    if (rc == 0) *host_comm = MPI_Comm_c2f(ch);
    return rc;
}

int carl_ph_set_range(carl_ph_t *cl, int64_t it_begin, int64_t it_end) {
    if (!cl) return -1;
    cl->it_begin = it_begin;
    cl->it_end   = it_end;
    cl->it0      = it_begin - 1;
    return 0;
}

int carl_ph_register_band(carl_ph_t *cl, int64_t nn, int64_t s_node, int64_t s_comp,
                          const double *xyz, const double *inv_mult,
                          const double *mass, int64_t s_mass_node, int64_t s_mass_comp,
                          int weights, int force_sign, double dt,
                          int64_t *nb_out, int32_t *nsub_out) {
    if (!cl || !nb_out || !nsub_out) return -1;
    cl->nn         = nn;
    cl->s_node     = s_node;
    cl->s_comp     = s_comp;
    cl->force_sign = (force_sign >= 0) ? 1 : -1;

    if (cl->xport == XP_NONE) {
        cl->nb   = 0;
        cl->nsub = 1;
        cl->alpha = (double *)malloc(sizeof(double));
        cl->alpha[0] = 1.0;
        *nb_out   = 0;
        *nsub_out = 1;
        return 0;
    }

    /* H0: exchange config & bounding boxes */
    int32_t nsub = 0, nbox = 0;
    double tau = 1e-6;
    double *alpha = NULL;
    double *boxes = NULL;

    if (cl->xport == XP_MPMD) {
        if (cl->hrank == 0) {
            int64_t hinfo[6] = {
                CARL_PH_API_VERSION, cl->model_id, cl->hsize, weights,
                (mass != NULL) ? 1 : 0, 0
            };
            MPI_Send(hinfo, 6, MPI_INT64_T, 0, TAG_H0_INFO, cl->inter_comm);
            MPI_Send(&dt,   1, MPI_DOUBLE,  0, TAG_H0_INFO + 1, cl->inter_comm);
            int32_t cfg[2] = {0, 0};
            MPI_Recv(cfg,  2, MPI_INT32_T, 0, TAG_H0_CFG, cl->inter_comm, MPI_STATUS_IGNORE);
            MPI_Recv(&tau, 1, MPI_DOUBLE,  0, TAG_H0_CFG + 1, cl->inter_comm, MPI_STATUS_IGNORE);
            nsub = cfg[0];
            nbox = cfg[1];
            alpha = (double *)malloc((size_t)nsub * sizeof(double));
            boxes = (double *)malloc((size_t)(6 * nbox) * sizeof(double));
            MPI_Recv(alpha, nsub,     MPI_DOUBLE, 0, TAG_H0_ALPHA, cl->inter_comm, MPI_STATUS_IGNORE);
            MPI_Recv(boxes, 6 * nbox, MPI_DOUBLE, 0, TAG_H0_BOXES, cl->inter_comm, MPI_STATUS_IGNORE);
        }
        int32_t cfg_b[2] = {nsub, nbox};
        MPI_Bcast(cfg_b, 2, MPI_INT32_T, 0, cl->host_comm);
        MPI_Bcast(&tau,  1, MPI_DOUBLE,  0, cl->host_comm);
        nsub = cfg_b[0];
        nbox = cfg_b[1];
        if (cl->hrank != 0) {
            alpha = (double *)malloc((size_t)nsub * sizeof(double));
            boxes = (double *)malloc((size_t)(6 * nbox) * sizeof(double));
        }
        MPI_Bcast(alpha, nsub,     MPI_DOUBLE, 0, cl->host_comm);
        MPI_Bcast(boxes, 6 * nbox, MPI_DOUBLE, 0, cl->host_comm);
    } else if (cl->xport == XP_FILE) {
        if (cl->hrank == 0) {
            char p_info[1152], p_cfg[1152];
            snprintf(p_info, sizeof(p_info), "%s/h0_host.bin", cl->spool_dir);
            snprintf(p_cfg,  sizeof(p_cfg),  "%s/h0_cfg.bin",  cl->spool_dir);
            struct { int64_t hinfo[6]; double dt; } msg = {
                {CARL_PH_API_VERSION, cl->model_id, cl->hsize, weights, (mass != NULL) ? 1 : 0, 0}, dt
            };
            write_atomic(p_info, &msg, sizeof(msg));
            wait_for_file(p_cfg);
            FILE *fp = fopen(p_cfg, "rb");
            if (!fp) MPI_Abort(cl->world, 22);
            int32_t cfg[2];
            if (fread(cfg, sizeof(int32_t), 2, fp) != 2 || fread(&tau, sizeof(double), 1, fp) != 1)
                MPI_Abort(cl->world, 22);
            nsub = cfg[0]; nbox = cfg[1];
            alpha = (double *)malloc((size_t)nsub * sizeof(double));
            boxes = (double *)malloc((size_t)(6 * nbox) * sizeof(double));
            if (fread(alpha, sizeof(double), (size_t)nsub, fp) != (size_t)nsub ||
                fread(boxes, sizeof(double), (size_t)(6 * nbox), fp) != (size_t)(6 * nbox))
                MPI_Abort(cl->world, 22);
            fclose(fp);
        }
        int32_t cfg_b[2] = {nsub, nbox};
        MPI_Bcast(cfg_b, 2, MPI_INT32_T, 0, cl->host_comm);
        MPI_Bcast(&tau,  1, MPI_DOUBLE,  0, cl->host_comm);
        nsub = cfg_b[0]; nbox = cfg_b[1];
        if (cl->hrank != 0) {
            alpha = (double *)malloc((size_t)nsub * sizeof(double));
            boxes = (double *)malloc((size_t)(6 * nbox) * sizeof(double));
        }
        MPI_Bcast(alpha, nsub,     MPI_DOUBLE, 0, cl->host_comm);
        MPI_Bcast(boxes, 6 * nbox, MPI_DOUBLE, 0, cl->host_comm);
    }

    cl->nsub  = nsub;
    cl->alpha = alpha;

    /* H1: local candidate filtering against boxes inflated by 10*tau */
    const double pad = 10.0 * tau;
    size_t cap = 256, ncand = 0;
    carl_cand_t *cands = (carl_cand_t *)malloc(cap * sizeof(carl_cand_t));

    for (int64_t i = 0; i < nn; ++i) {
        const double x = xyz[i * s_node + 0 * s_comp];
        const double y = xyz[i * s_node + 1 * s_comp];
        const double z = xyz[i * s_node + 2 * s_comp];
        int inside = 0;
        for (int b = 0; b < nbox; ++b) {
            const double *bx = boxes + 6 * b;
            if (x >= bx[0] - pad && x <= bx[3] + pad &&
                y >= bx[1] - pad && y <= bx[4] + pad &&
                z >= bx[2] - pad && z <= bx[5] + pad) {
                inside = 1;
                break;
            }
        }
        if (!inside) continue;
        if (ncand == cap) {
            cap *= 2;
            cands = (carl_cand_t *)realloc(cands, cap * sizeof(carl_cand_t));
        }
        carl_cand_t *e = &cands[ncand++];
        e->idx      = (int32_t)i;
        e->pad      = 0;
        e->x        = x;
        e->y        = y;
        e->z        = z;
        e->inv_mult = inv_mult ? inv_mult[i] : 1.0;
        if (mass) {
            e->mx = mass[i * s_mass_node + 0 * s_mass_comp];
            e->my = mass[i * s_mass_node + 1 * s_mass_comp];
            e->mz = mass[i * s_mass_node + 2 * s_mass_comp];
        } else {
            e->mx = e->my = e->mz = 0.0;
        }
    }
    free(boxes);

    /* H2 -> H5: send candidates to CArl, receive sorted (idx, w) map */
    int64_t nb = 0;
    int32_t *idx = NULL;
    double  *w   = NULL;

    if (cl->xport == XP_MPMD) {
        int64_t nc64 = (int64_t)ncand;
        MPI_Send(&nc64, 1, MPI_INT64_T, 0, TAG_H2_CNT, cl->inter_comm);
        if (ncand > 0) {
            MPI_Send(cands, (int)(ncand * sizeof(carl_cand_t)), MPI_BYTE, 0, TAG_H2_DATA, cl->inter_comm);
        }
        MPI_Recv(&nb, 1, MPI_INT64_T, 0, TAG_H5_NB, cl->inter_comm, MPI_STATUS_IGNORE);
        if (nb > 0) {
            idx = (int32_t *)malloc((size_t)nb * sizeof(int32_t));
            w   = (double  *)malloc((size_t)nb * sizeof(double));
            MPI_Recv(idx, (int)nb, MPI_INT32_T, 0, TAG_H5_IDX, cl->inter_comm, MPI_STATUS_IGNORE);
            MPI_Recv(w,   (int)nb, MPI_DOUBLE,  0, TAG_H5_W,   cl->inter_comm, MPI_STATUS_IGNORE);
        }
    } else if (cl->xport == XP_FILE) {
        /* Gather counts on host rank 0, write single h2_cand.bin, read single h5_map.bin */
        int64_t nc64 = (int64_t)ncand;
        int64_t *all_nc = NULL;
        if (cl->hrank == 0) all_nc = (int64_t *)malloc((size_t)cl->hsize * sizeof(int64_t));
        MPI_Gather(&nc64, 1, MPI_INT64_T, all_nc, 1, MPI_INT64_T, 0, cl->host_comm);

        int *rcounts = NULL, *displs = NULL;
        carl_cand_t *all_c = NULL;
        int64_t tot_nc = 0;
        if (cl->hrank == 0) {
            rcounts = (int *)malloc((size_t)cl->hsize * sizeof(int));
            displs  = (int *)malloc((size_t)cl->hsize * sizeof(int));
            for (int r = 0; r < cl->hsize; ++r) {
                rcounts[r] = (int)(all_nc[r] * (int64_t)sizeof(carl_cand_t));
                displs[r]  = (int)(tot_nc    * (int64_t)sizeof(carl_cand_t));
                tot_nc    += all_nc[r];
            }
            all_c = (carl_cand_t *)malloc((size_t)(tot_nc > 0 ? tot_nc : 1) * sizeof(carl_cand_t));
        }
        MPI_Gatherv(cands, (int)(ncand * sizeof(carl_cand_t)), MPI_BYTE,
                    all_c, rcounts, displs, MPI_BYTE, 0, cl->host_comm);

        int64_t *all_nb = NULL;
        int32_t *all_idx = NULL;
        double  *all_w   = NULL;
        if (cl->hrank == 0) {
            char p_c[1152], p_c_tmp[1152], p_m[1152];
            snprintf(p_c,     sizeof(p_c),     "%s/h2_cand.bin",     cl->spool_dir);
            snprintf(p_c_tmp, sizeof(p_c_tmp), "%s/h2_cand.bin.tmp", cl->spool_dir);
            snprintf(p_m,     sizeof(p_m),     "%s/h5_map.bin",      cl->spool_dir);
            FILE *fp = fopen(p_c_tmp, "wb");
            if (!fp) MPI_Abort(cl->world, 23);
            int64_t hs = cl->hsize;
            fwrite(&hs, sizeof(int64_t), 1, fp);
            fwrite(all_nc, sizeof(int64_t), (size_t)cl->hsize, fp);
            if (tot_nc > 0) fwrite(all_c, sizeof(carl_cand_t), (size_t)tot_nc, fp);
            fflush(fp); fsync(fileno(fp)); fclose(fp);
            rename(p_c_tmp, p_c);

            wait_for_file(p_m);
            fp = fopen(p_m, "rb");
            if (!fp) MPI_Abort(cl->world, 24);
            all_nb = (int64_t *)malloc((size_t)cl->hsize * sizeof(int64_t));
            if (fread(all_nb, sizeof(int64_t), (size_t)cl->hsize, fp) != (size_t)cl->hsize)
                MPI_Abort(cl->world, 24);
            int64_t tot_nb = 0;
            for (int r = 0; r < cl->hsize; ++r) tot_nb += all_nb[r];
            all_idx = (int32_t *)malloc((size_t)(tot_nb > 0 ? tot_nb : 1) * sizeof(int32_t));
            all_w   = (double  *)malloc((size_t)(tot_nb > 0 ? tot_nb : 1) * sizeof(double));
            if (tot_nb > 0) {
                if (fread(all_idx, sizeof(int32_t), (size_t)tot_nb, fp) != (size_t)tot_nb ||
                    fread(all_w,   sizeof(double),  (size_t)tot_nb, fp) != (size_t)tot_nb)
                    MPI_Abort(cl->world, 24);
            }
            fclose(fp);
            free(all_nc); free(rcounts); free(displs); free(all_c);
        }

        MPI_Scatter(all_nb, 1, MPI_INT64_T, &nb, 1, MPI_INT64_T, 0, cl->host_comm);
        int64_t off_n = 0;
        MPI_Exscan(&nb, &off_n, 1, MPI_INT64_T, MPI_SUM, cl->host_comm);
        if (cl->hrank == 0) off_n = 0;
        cl->file_offset_nodes = off_n;

        int *scounts = NULL, *sdispls = NULL;
        if (cl->hrank == 0) {
            scounts = (int *)malloc((size_t)cl->hsize * sizeof(int));
            sdispls = (int *)malloc((size_t)cl->hsize * sizeof(int));
            int acc = 0;
            for (int r = 0; r < cl->hsize; ++r) {
                scounts[r] = (int)all_nb[r];
                sdispls[r] = acc;
                acc += scounts[r];
            }
        }
        if (nb > 0) {
            idx = (int32_t *)malloc((size_t)nb * sizeof(int32_t));
            w   = (double  *)malloc((size_t)nb * sizeof(double));
        }
        MPI_Scatterv(all_idx, scounts, sdispls, MPI_INT32_T, idx, (int)nb, MPI_INT32_T, 0, cl->host_comm);
        MPI_Scatterv(all_w,   scounts, sdispls, MPI_DOUBLE,  w,   (int)nb, MPI_DOUBLE,  0, cl->host_comm);
        if (cl->hrank == 0) {
            free(all_nb); free(all_idx); free(all_w); free(scounts); free(sdispls);
        }
    }

    free(cands);
    cl->nb  = nb;
    cl->idx = idx;
    cl->w   = w;

    /* Allocate C-side fb_prev_h fallback (also bound for C callers) */
    if (nb > 0) {
        cl->fb_prev_h = (double *)calloc((size_t)(3 * nb), sizeof(double));
    }

    *nb_out   = nb;
    *nsub_out = nsub;
    return 0;
}

int carl_ph_band_map(const carl_ph_t *cl, const int32_t **idx, const double **w,
                     const double **alpha, int32_t *force_sign) {
    if (!cl) return -1;
    if (idx)        *idx        = cl->idx;
    if (w)          *w          = cl->w;
    if (alpha)      *alpha      = cl->alpha;
    if (force_sign) *force_sign = cl->force_sign;
    return 0;
}

int carl_ph_bind_rows(carl_ph_t *cl, double *fb_h, double *vb_h,
                      double *fb_d, double *vb_d, int32_t *staged) {
    if (!cl || !staged) return -1;
    cl->fb_h = fb_h;
    cl->vb_h = vb_h;
    cl->fb_d = fb_d;
    cl->vb_d = vb_d;

    int gpu_mpi = 0;
    if (cl->xport == XP_MPMD && fb_d != NULL && vb_d != NULL) {
        const char *env_gpu = getenv("MPICH_GPU_SUPPORT_ENABLED");
        const char *env_stg = getenv("CARL_PH_STAGED");
        if (env_gpu && strcmp(env_gpu, "1") == 0 && !(env_stg && strcmp(env_stg, "1") == 0)) {
            gpu_mpi = 1;
        }
    }
    cl->use_gpu_mpi = gpu_mpi;
    *staged = gpu_mpi ? 0 : 1;
    return 0;
}

int carl_ph_last_commits(const carl_ph_t *c) {
    if (!c || !c->in_pass) return 0;
    return (c->sub == c->nsub && c->last_mode == CARL_CORRECT && !(c->cur_flags & CARL_FLAG_NO_COMMIT)) ? 1 : 0;
}

int carl_ph_step(carl_ph_t *c, int64_t *it, int32_t *isub, int32_t *act, int32_t *prev_op) {
    if (!c || !it || !isub || !act || !prev_op) return 0;
    *act     = CARL_ACT_NONE;
    *prev_op = 0;

    if (c->xport == XP_NONE) {
        *isub = 1;
        ++(*it);
        return (*it <= c->it_end) ? 1 : 0;
    }

    if (c->in_pass && c->sub < c->nsub) {
        ++c->sub;
        *isub = c->sub;
        ++(*it);
        return 1;
    }

    /* End of previous pass: send gathered band velocity & commit fb_prev if CORRECT */
    int finished_correct = 0;
    if (c->in_pass) {
        xp_send_vb(c);
        if (c->last_mode == CARL_CORRECT && !(c->cur_flags & CARL_FLAG_NO_COMMIT)) {
            finished_correct = 1;
            if (c->fb_prev_h && c->fb_h && c->nb > 0) {
                memcpy(c->fb_prev_h, c->fb_h, (size_t)(3 * c->nb) * sizeof(double));
            }
        }
        c->in_pass = 0;
    }

    /* Wait for next command header: {mode, n_macro, k_iter, seq, flags} */
    int64_t h[5] = {CARL_STOP, 0, 0, 0, 0};
    xp_recv_hdr(c, h);
    const int     mode  = (int)h[0];
    const int64_t seq   = h[3];
    const int64_t flags = h[4];

    if (mode == CARL_STOP) {
        carl_probe_mode = CARL_OFF;
        return 0;
    }

    c->cur_seq   = seq;
    c->cur_flags = flags;
    c->last_mode = mode;

    if (mode == CARL_LINKED || mode == CARL_CORRECT) {
        xp_recv_fb(c);
    }

    if (flags & CARL_FLAG_RESET_PREV) {
        *prev_op = 2; /* zero fb_prev */
        if (c->fb_prev_h && c->nb > 0) {
            memset(c->fb_prev_h, 0, (size_t)(3 * c->nb) * sizeof(double));
        }
    } else if (finished_correct) {
        *prev_op = 1; /* copy previous pass's fb -> fb_prev (caller copies BEFORE loading new fb if staged!) */
    }

    if (mode == CARL_FREE) {
        if (flags & CARL_FLAG_RESTORE) {
            *act   = CARL_ACT_RESTORE;
            c->it0 = c->it_begin - 1;
        } else {
            *act   = CARL_ACT_SAVE;
            c->it0 = *it;
        }
    } else if (mode == CARL_LINKED) {
        *act = CARL_ACT_ZERO;
    } else if (mode == CARL_CORRECT) {
        *act = CARL_ACT_RESTORE;
    }

    carl_probe_mode = mode;
    c->in_pass = 1;
    c->sub     = 1;
    *isub      = 1;
    *it        = c->it0 + 1;
    return 1;
}

void carl_ph_scatter_force_host(const carl_ph_t *c, double *F, int32_t isub) {
    if (!c || c->nb == 0 || carl_probe_mode == CARL_OFF) return;
    const double a     = c->alpha[isub - 1];
    const double oma   = 1.0 - a;
    const double sgn   = (double)c->force_sign;
    const int64_t sn   = c->s_node;
    const int64_t sc   = c->s_comp;

    if (carl_probe_mode == CARL_FREE) {
        if (!c->fb_prev_h || oma == 0.0) return;
        for (int64_t k = 0; k < c->nb; ++k) {
            const double fac = sgn * oma * c->w[k];
            const int64_t base = (int64_t)c->idx[k] * sn;
            for (int comp = 0; comp < 3; ++comp) {
                F[base + comp * sc] += fac * c->fb_prev_h[3 * k + comp];
            }
        }
    } else if (carl_probe_mode == CARL_LINKED) {
        for (int64_t k = 0; k < c->nb; ++k) {
            const double fac = sgn * a * c->w[k];
            const int64_t base = (int64_t)c->idx[k] * sn;
            for (int comp = 0; comp < 3; ++comp) {
                F[base + comp * sc] += fac * c->fb_h[3 * k + comp];
            }
        }
    } else if (carl_probe_mode == CARL_CORRECT) {
        for (int64_t k = 0; k < c->nb; ++k) {
            const double w_k = sgn * c->w[k];
            const int64_t base = (int64_t)c->idx[k] * sn;
            for (int comp = 0; comp < 3; ++comp) {
                const double fp = c->fb_prev_h ? c->fb_prev_h[3 * k + comp] : 0.0;
                const double fn = c->fb_h[3 * k + comp];
                F[base + comp * sc] += w_k * (oma * fp + a * fn);
            }
        }
    }
}

void carl_ph_gather_velocity_host(carl_ph_t *c, const double *V, const double *A,
                                  double coef_a, int32_t isub) {
    if (!c || carl_probe_mode == CARL_OFF || isub != c->nsub || c->nb == 0) return;
    const int64_t sn = c->s_node;
    const int64_t sc = c->s_comp;
    if (A && coef_a != 0.0) {
        for (int64_t k = 0; k < c->nb; ++k) {
            const double wk = c->w[k];
            const int64_t base = (int64_t)c->idx[k] * sn;
            for (int comp = 0; comp < 3; ++comp) {
                const int64_t pos = base + comp * sc;
                c->vb_h[3 * k + comp] = wk * (V[pos] + coef_a * A[pos]);
            }
        }
    } else {
        for (int64_t k = 0; k < c->nb; ++k) {
            const double wk = c->w[k];
            const int64_t base = (int64_t)c->idx[k] * sn;
            for (int comp = 0; comp < 3; ++comp) {
                c->vb_h[3 * k + comp] = wk * V[base + comp * sc];
            }
        }
    }
}

int carl_ph_finalize(carl_ph_t **cl_ptr) {
    if (!cl_ptr || !*cl_ptr) return 0;
    carl_ph_t *c = *cl_ptr;
    if (c->inter_comm != MPI_COMM_NULL) MPI_Comm_free(&c->inter_comm);
    if (c->host_comm  != MPI_COMM_NULL) MPI_Comm_free(&c->host_comm);
    free(c->idx);
    free(c->w);
    free(c->alpha);
    free(c->fb_prev_h);
    free(c);
    *cl_ptr = NULL;
    carl_probe_mode = CARL_OFF;
    return 0;
}
