#ifndef CARL_PH_CLIENT_H
#define CARL_PH_CLIENT_H

#include <stdint.h>
#include <mpi.h>

#ifdef __cplusplus
extern "C" {
#endif

#define CARL_PH_API_VERSION 2

/* Coupling pass modes */
enum {
    CARL_OFF     = 0,
    CARL_FREE    = 1,
    CARL_LINKED  = 2,
    CARL_CORRECT = 3,
    CARL_STOP    = 4
};

/* Host state actions requested at start of a pass */
enum {
    CARL_ACT_NONE    = 0,
    CARL_ACT_SAVE    = 1,
    CARL_ACT_ZERO    = 2,
    CARL_ACT_RESTORE = 3
};

/* Partition-of-unity weighting schemes on duplicated MPI band nodes */
enum {
    CARL_W_OWNER   = 0,  /* exact bit-reproducible unique owner (min rank) */
    CARL_W_INVMULT = 1   /* 1 / multiplicity across ranks */
};

/* Header flags (bitmask) */
enum {
    CARL_FLAG_NONE        = 0,
    CARL_FLAG_RESTORE     = 1,  /* FREE restores initial saved state instead of saving */
    CARL_FLAG_RESET_PREV  = 2,  /* reset stored previous-step band force fb_prev = 0 */
    CARL_FLAG_NO_COMMIT   = 4   /* CORRECT does not overwrite fb_prev (e.g. V2-G-rep test) */
};

typedef struct carl_ph carl_ph_t;

/* Global read-only mode flag written by libcarl_ph_client */
extern int carl_probe_mode;

/*
 * Initialize client transport and split world communicator.
 * transport: "mpmd" | "file:<spool_dir>" | "none" | NULL/"" (reads $CARL_PH_TRANSPORT, default "none").
 * model_id : 1 (Model A, e.g. SPECFEM3D / libMesh) or 2 (Model B, e.g. SEM3D).
 * host_comm: output communicator the host solver must use instead of MPI_COMM_WORLD.
 */
int carl_ph_init  (MPI_Comm world, const char *transport, int model_id,
                   MPI_Comm *host_comm, carl_ph_t **cl);
int carl_ph_init_f(MPI_Fint world, const char *transport, int model_id,
                   MPI_Fint *host_comm, carl_ph_t **cl);

/* Step range for transport == "none" and initial step index tracking. */
int carl_ph_set_range(carl_ph_t *cl, int64_t it_begin, int64_t it_end);

/*
 * Startup handshake H0..H5:
 *   xyz      : nodal coordinates in host layout a[i*s_node + c*s_comp], i in [0,nn), c in {0,1,2}.
 *   inv_mult : [nn] 1 / MPI rank multiplicity per local node (NULL => assumed 1.0).
 *   mass     : assembled lumped nodal mass (NULL or same layout as xyz, OR scalar [nn] if s_mass_comp==0).
 *   s_mass_node, s_mass_comp: strides for mass (for scalar mass[nn], pass s_mass_node=1, s_mass_comp=0).
 *   weights  : CARL_W_OWNER or CARL_W_INVMULT.
 *   force_sign: +1 if F accumulates external forces as +f_ext (a = M^-1(-Ku + f_ext)), -1 if inverted.
 *   dt       : host solver substep size (verified against CArl's nsub*dt == dT).
 */
int carl_ph_register_band(carl_ph_t *cl, int64_t nn, int64_t s_node, int64_t s_comp,
                          const double *xyz, const double *inv_mult,
                          const double *mass, int64_t s_mass_node, int64_t s_mass_comp,
                          int weights, int force_sign, double dt,
                          int64_t *nb, int32_t *nsub);

/* Read-only host views valid until carl_ph_finalize. alpha[0..nsub-1] are unsigned in (0,1]. */
int carl_ph_band_map(const carl_ph_t *cl, const int32_t **idx, const double **w,
                     const double **alpha, int32_t *force_sign);

/*
 * Bind row buffers fb[3*nb], fb_prev[3*nb], vb[3*nb] (interleaved comp-major [3][nb] in Fortran == [nb][3] in C).
 * Device pointers fb_d, vb_d may be NULL on CPU builds.
 * *staged = 1 means host caller must H2D fb before pass and D2H vb after pass (O(nb) bytes).
 */
int carl_ph_bind_rows(carl_ph_t *cl, double *fb_h, double *vb_h,
                      double *fb_d, double *vb_d, int32_t *staged);

/*
 * Main time-loop driver (replaces host `do it = it_begin, it_end`):
 *   Returns 1 to execute one substep (*it updated/rewound, *isub in 1..nsub, *act applied BEFORE substep),
 *   0 to exit loop cleanly.
 *   *prev_op: 0=keep fb_prev, 1=copy fb->fb_prev (after CORRECT finished), 2=zero fb_prev (after reset).
 */
int carl_ph_step(carl_ph_t *cl, int64_t *it, int32_t *isub, int32_t *act, int32_t *prev_op);
/* Returns 1 if the currently finishing pass is a committing CARL_CORRECT (so caller should snapshot fb->fb_prev). */
int carl_ph_last_commits(const carl_ph_t *cl);

/* CPU helpers for C/C++ hosts (libMesh / CPU codes); GPU hosts use OpenACC kernels in carl_ph_client_f. */
void carl_ph_scatter_force_host  (const carl_ph_t *cl, double *F, int32_t isub);
void carl_ph_gather_velocity_host(carl_ph_t *cl, const double *V, const double *A,
                                  double coef_a, int32_t isub);

int carl_ph_finalize(carl_ph_t **cl);

#ifdef __cplusplus
}
#endif

#endif /* CARL_PH_CLIENT_H */
