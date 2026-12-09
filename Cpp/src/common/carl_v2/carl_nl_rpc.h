#ifndef CARL_NL_RPC_H
#define CARL_NL_RPC_H

#include <stdint.h>

/*
 * Narrow RPC protocol between CArl_PH_v2 (color 0) and external nonlinear Model A
 * (libmesh_nl_carl_client, color 1) over MPI_Intercomm (tag base 0xCA20 + 1).
 *
 * Sign convention (SPD interface Jacobian S = S_A + H_B):
 *   - Model A equilibrium: M_A a_A + D_A v_A + f_int(u_A) = f_ext - C_A^T Lambda
 *   - FREE_NL(n, Lambda) returns g_A = C_A v_A^{n+1}(Lambda)  (dg_A/dLambda = -S_A)
 *   - APPLY_TANGENT(x)   returns +S_A x = +(gamma/(beta*dT)) C_A J_A^{-1} C_A^T x
 *   - Residual G(Lambda) = C_B v_B(Lambda) - g_A(Lambda), dG/dLambda = S_A + H_B > 0
 */

enum {
    NL_OP_INIT              = 10,
    NL_OP_FREE_NL           = 11, /* NL-2: FREE_NL; NL-3: ADVANCE_A */
    NL_OP_APPLY_TANGENT     = 12, /* NL-2 only: y = S_A x */
    NL_OP_APPLY_TANGENT_BLK = 13, /* NL-2 only: Y = S_A X (blocked KSPMatSolve) */
    NL_OP_COMMIT            = 14, /* Accept trial state at t_{n+1} */
    NL_OP_TAYLOR_TEST       = 15, /* Gate G2.0 FD tangent slope-2 check */
    NL_OP_STOP              = 19
};

enum {
    NL_TAG_HDR    = 400,
    NL_TAG_VEC_IN = 401,
    NL_TAG_VEC_OUT= 402,
    NL_TAG_META   = 403,
    NL_TAG_STATS  = 404
};

/* FREE_NL flags */
enum {
    NL_FREE_FLAG_NONE        = 0,
    NL_FREE_FLAG_RESET_U     = 1, /* force initial guess u_tr = u_pred (bitwise idempotency) */
    NL_FREE_FLAG_EXACT_TAN   = 2  /* force tangent assembly+factor at converged u_tr */
};

#define NL_NSTATS 16
/*
 * stats[0]  = n_yield_soil
 * stats[1]  = n_yield_bldg
 * stats[2]  = n_yield_band
 * stats[3]  = max_epbar_soil
 * stats[4]  = max_epbar_bldg
 * stats[5]  = band_goct
 * stats[6]  = E_kin_A
 * stats[7]  = E_el_A
 * stats[8]  = E_hard_A
 * stats[9]  = D_plast_A
 * stats[10] = a_newton_its
 * stats[11] = a_refactors
 * stats[12] = t_eval_s
 * stats[13] = t_fact_s
 * stats[14] = t_solve_s
 * stats[15] = converged (1.0 or 0.0)
 */

#endif /* CARL_NL_RPC_H */
