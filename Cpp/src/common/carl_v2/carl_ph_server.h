#ifndef CARL_PH_SERVER_H
#define CARL_PH_SERVER_H

#include "carl_ph_client.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct carl_ph_srv carl_ph_srv_t;

typedef struct {
    int     model_id;
    int     mode;
    int64_t seq;
    double *vB_out; /* caller-owned [3*NB] buffer filled on wait */
} carl_ph_pass_t;

/*
 * Open CArl server side.
 * transport: "mpmd" | "file:<spool_dir>".
 * carl_comm: output communicator for CArl ranks (color 0 in mpmd, dup(world) in file).
 */
int carl_ph_srv_open(MPI_Comm world, const char *transport,
                     MPI_Comm *carl_comm, carl_ph_srv_t **srv);

/* Query whether a model_id (e.g., 1 or 2) is connected in MPMD mode, and get its intercomm. */
int      carl_ph_srv_has_model(const carl_ph_srv_t *srv, int model_id);
MPI_Comm carl_ph_srv_intercomm(const carl_ph_srv_t *srv, int model_id);

/*
 * Register band for `model_id` (executes H0..H5 + fatal checks C1..C5 = Gate V2-G-map).
 * XB    : [3*NB] band node coordinates [x0,y0,z0, x1,y1,z1, ...] in C_B column order (only needed on carl rank 0).
 * tau   : coordinate matching tolerance (e.g. 1e-6 * h_min; if <= 0, auto 1e-5).
 * nsub  : substeps per macro step; alpha[nsub]: ramp weights j/nsub.
 * dT    : expected macro step size (verified against nsub * dt_host).
 * MB_out: optional [3*NB] output assembled lumped mass per band DOF (filled on all carl ranks if non-NULL).
 * has_mass_out: optional output flag (1 if host supplied mass, 0 otherwise).
 */
int carl_ph_srv_band(carl_ph_srv_t *srv, int model_id, int64_t NB, const double *XB,
                     double tau, int32_t nsub, const double *alpha, double dT,
                     double *MB_out, int *has_mass_out);

/*
 * Start a non-blocking pass (FREE, LINKED, or CORRECT) on `model_id`.
 * fB_in : [3*NB] band nodal forces (in C_B column order; NULL for FREE; only needed on carl rank 0).
 * vB_out: [3*NB] output band nodal velocities (filled on carl rank 0 upon carl_ph_srv_wait_pass).
 * Collective over carl_comm!
 */
int carl_ph_srv_start_pass(carl_ph_srv_t *srv, int model_id, int mode,
                           int64_t n_macro, int32_t k_iter, int64_t flags,
                           const double *fB_in, double *vB_out,
                           carl_ph_pass_t *pass);

/* Complete pass and deterministically reduce vB_out on carl rank 0 (collective on carl_comm). */
int carl_ph_srv_wait_pass(carl_ph_srv_t *srv, carl_ph_pass_t *pass);

/* Convenience synchronous pass (start + wait). */
int carl_ph_srv_pass(carl_ph_srv_t *srv, int model_id, int mode,
                     int64_t n_macro, int32_t k_iter, int64_t flags,
                     const double *fB_in, double *vB_out);

/* Send CARL_STOP to a specific connected model_id (collective on carl_comm). */
int carl_ph_srv_stop_model(carl_ph_srv_t *srv, int model_id);

/* Close server and free all resources. */
int carl_ph_srv_close(carl_ph_srv_t **srv);

#ifdef __cplusplus
}
#endif

#endif /* CARL_PH_SERVER_H */
