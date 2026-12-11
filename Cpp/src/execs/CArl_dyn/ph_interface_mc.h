#pragma once
// ===========================================================================
//  Zero-Thickness Split-Node Goodman / Mohr-Coulomb No-Tension Interface
//  Elements for Rock/Dam Abutment Contact (Gamma_df, 17th ICOLD Theme A)
//
//  Kinematics (local orthonormal frame (n, t1, t2), n points rock -> dam):
//    jump g = u_dam - u_rock = (g_n, g_t1, g_t2)
//  Constitutive law (ICOLD Sec. 4.2.2):
//    - Normal no-tension opening/closing:
//        t_n^tr = t_{n0} + k_n * g_n
//        if t_n^tr > 0  -> OPEN: t_n = k_reg * g_n, t_t = k_reg * g_t, debonded = true
//    - Closed Mohr-Coulomb friction (non-associative, psi = 0):
//        t_n = t_n^tr <= 0
//        t_t^tr = t_{t0} + k_t * (g_t - g_t^p_prev)
//        c_cur  = debonded_prev ? c_res : c0   (c0 = 1.5 MPa, c_res = 0)
//        Phi    = ||t_t^tr|| - (c_cur - t_n * tan(phi))   (phi = 60 deg)
//        if Phi > 0 -> radial return on (t1, t2), debonded = true,
//                      nonsymmetric consistent tangent d(t_t)/d(g_n) = -tan(phi) * m_hat!
//  Excluded from Rayleigh beta*K0 damping (Hall 2006).
// ===========================================================================
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace carl_nl
{
struct IFParams
{
  double kn = 2.0e11;       // normal penalty stiffness [Pa/m] (~20*E/h_e)
  double kt = 2.0e11;       // tangential penalty stiffness [Pa/m]
  double c0 = 1.5e6;        // intact cohesion [Pa] (ICOLD Sec. 4.2.2)
  double c_res = 0.0;       // residual cohesion after full debonding [Pa]
  double phi_deg = 60.0;    // friction angle [deg] (ICOLD Sec. 4.2.2)
  double ft0 = -1.0;        // intact tensile bond [Pa]; <0 -> exact MC apex (c0-c_res)/tan(phi)
  double dc = 2.0e-3;       // cohesive softening distance [m] (G_fII ~ 0.5*c0*dc = 1500 N/m; 0 -> brittle)
  double tan_phi = 1.7320508075688772;
  double reg_fac = 1e-6;    // tiny open-gap tangent regularization for nonsingularity

  void finalize()
  {
    tan_phi = std::tan(phi_deg * (3.14159265358979323846 / 180.0));
  }
};

struct IFGPState
{
  double gp_t[2] = {0.0, 0.0}; // plastic tangential slip [m] in (t1, t2)
  double kappa = 0.0;          // cumulative cohesive debonding displacement (slip + opening) [m]
  bool debonded = false;       // true once any opening/slip occurred (used only when dc <= 0)
  double diss = 0.0;           // cumulative frictional + cohesive fracture dissipation [J/m^2]
};

struct IFEval
{
  double t_loc[3] = {0, 0, 0};     // total local traction (t_n, t_t1, t_t2) [Pa]
  double dt_loc[3] = {0, 0, 0};    // incremental dynamic traction t - t0 [Pa] (cancellation-free!)
  double D_loc[3][3] = {};         // exact consistent tangent d(t_loc)/d(g_loc) [Pa/m]
  bool opened = false;
  bool slipped = false;
  double gap_n = 0.0;              // normal opening [m]
  double slip_mag = 0.0;           // ||g_t^p|| [m]
  double ddiss = 0.0;              // incremental frictional + cohesive dissipation [J/m^2]
  IFGPState trial;
};

inline void evaluate_interface_mc(const IFParams& p,
                                  const double g_loc[3],
                                  const double t0_loc[3],
                                  const IFGPState& prev,
                                  IFEval& out)
{
  out.trial = prev;
  out.opened = false;
  out.slipped = false;
  out.ddiss = 0.0;
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      out.D_loc[i][j] = 0.0;

  const double k_reg = p.reg_fac * p.kn;
  const double dtn_el = p.kn * g_loc[0];
  const double tn_tr  = t0_loc[0] + dtn_el;

  const double dc_c   = std::max(0.0, p.c0 - p.c_res);
  const double ft_apx = (p.tan_phi > 1e-12) ? (dc_c / p.tan_phi) : 0.0;
  const double ft0_eff = (p.ft0 >= 0.0) ? std::min(p.ft0, ft_apx) : ft_apx;
  const bool smooth_cz = (p.dc > 1e-12 && dc_c > 0.0);

  auto beta_fn = [&](double kap) -> double {
    if (!smooth_cz) return (prev.debonded ? 0.0 : 1.0);
    const double x = kap / p.dc;
    return (x > 60.0) ? 0.0 : std::exp(-x);
  };
  auto coh_fn = [&](double kap) -> double { return p.c_res + dc_c * beta_fn(kap); };
  auto dcoh_fn = [&](double kap) -> double {
    return smooth_cz ? (-(dc_c / p.dc) * beta_fn(kap)) : 0.0;
  };
  auto ft_fn = [&](double kap) -> double { return ft0_eff * beta_fn(kap); };
  auto dft_fn = [&](double kap) -> double {
    return smooth_cz ? (-(ft0_eff / p.dc) * beta_fn(kap)) : 0.0;
  };

  const double ft_prev = ft_fn(prev.kappa);

  // ---------------- Regime 1: Mode-I Cohesive Opening / Fully Open Gap ----------------
  if (tn_tr > ft_prev)
  {
    out.opened = true;
    out.trial.debonded = true;
    if (smooth_cz && ft_prev > 1e-12)
    {
      // Implicit backward-Euler Mode-I cohesive opening:
      //   F(dn) = tn_tr - kn*dn - (ft(kap_n + dn) + k_reg*dn) = 0
      // Strictly monotone since kn + k_reg + dft > 0 (|dft| << kn)!
      double dn = (tn_tr - ft_prev) / std::max(p.kn + k_reg + dft_fn(prev.kappa), 0.1 * p.kn);
      if (dn < 0.0) dn = 0.0;
      for (int it = 0; it < 12; ++it)
      {
        const double kap = prev.kappa + dn;
        const double F   = tn_tr - (p.kn + k_reg) * dn - ft_fn(kap);
        if (std::abs(F) <= 1e-14 * std::max(std::abs(tn_tr), p.c0)) break;
        const double dF  = -(p.kn + k_reg) - dft_fn(kap);
        dn -= F / dF;
        if (dn < 0.0) dn = 0.0;
      }
      const double kap_new = prev.kappa + dn;
      const double ft_new  = ft_fn(kap_new);
      const double dft_new = dft_fn(kap_new);
      out.trial.kappa = kap_new;
      out.t_loc[0]    = ft_new + k_reg * dn;
      out.dt_loc[0]   = out.t_loc[0] - t0_loc[0];
      out.D_loc[0][0] = p.kn * (dft_new + k_reg) / (p.kn + k_reg + dft_new);
      out.gap_n       = dn;
      out.ddiss       = 0.5 * (ft_prev + ft_new) * dn;
      out.trial.diss  = prev.diss + out.ddiss;
    }
    else
    {
      // Fully debonded zero-tension open gap (or c0 == c_res == 0 pure Coulomb, e.g. Gate D8)
      const double dn = (tn_tr - ft_prev) / p.kn;
      out.t_loc[0]    = k_reg * g_loc[0];
      out.dt_loc[0]   = out.t_loc[0] - t0_loc[0];
      out.D_loc[0][0] = k_reg;
      out.gap_n       = std::max(0.0, dn);
    }
    // Shear traction vanishes smoothly at the cohesive tensile apex (tau_max(ft) = 0!)
    out.t_loc[1]    = k_reg * (g_loc[1] - prev.gp_t[0]);
    out.t_loc[2]    = k_reg * (g_loc[2] - prev.gp_t[1]);
    out.dt_loc[1]   = out.t_loc[1] - t0_loc[1];
    out.dt_loc[2]   = out.t_loc[2] - t0_loc[2];
    out.D_loc[1][1] = k_reg;
    out.D_loc[2][2] = k_reg;
    out.slip_mag    = std::hypot(prev.gp_t[0], prev.gp_t[1]);
    return;
  }

  // ---------------- Regime 2 & 3: Closed Contact (tn_tr <= ft_prev) ----------------
  out.t_loc[0]    = tn_tr;
  out.dt_loc[0]   = dtn_el; // exact cancellation-free normal increment!
  out.D_loc[0][0] = p.kn;
  out.gap_n       = 0.0;

  const double dtt1_el = p.kt * (g_loc[1] - prev.gp_t[0]);
  const double dtt2_el = p.kt * (g_loc[2] - prev.gp_t[1]);
  const double tt1_tr  = t0_loc[1] + dtt1_el;
  const double tt2_tr  = t0_loc[2] + dtt2_el;
  const double tau_tr  = std::hypot(tt1_tr, tt2_tr);
  const double c_prev  = coh_fn(prev.kappa);
  const double tau_max_prev = std::max(0.0, c_prev - tn_tr * p.tan_phi);
  const double phi_tr  = tau_tr - tau_max_prev;

  if (phi_tr <= 0.0 || tau_tr <= 1e-30)
  {
    // STICK (exact cancellation-free incremental traction!)
    out.t_loc[1]    = tt1_tr;
    out.t_loc[2]    = tt2_tr;
    out.dt_loc[1]   = dtt1_el;
    out.dt_loc[2]   = dtt2_el;
    out.D_loc[1][1] = p.kt;
    out.D_loc[2][2] = p.kt;
    out.slip_mag    = std::hypot(prev.gp_t[0], prev.gp_t[1]);
  }
  else
  {
    // SLIP (non-associative radial return on tangential plane, psi = 0, with smooth exponential slip-weakening!)
    out.slipped = true;
    out.trial.debonded = true;
    const double m1 = tt1_tr / tau_tr;
    const double m2 = tt2_tr / tau_tr;

    double dgam = 0.0;
    if (smooth_cz)
    {
      // Implicit backward-Euler slip-weakening:
      //   G(dgam) = tau_tr - kt*dgam - max(0, c(kap_n + dgam) - tn_tr*tan(phi)) = 0
      dgam = phi_tr / std::max(p.kt + dcoh_fn(prev.kappa), 0.1 * p.kt);
      if (dgam < 0.0) dgam = 0.0;
      for (int it = 0; it < 12; ++it)
      {
        const double kap  = prev.kappa + dgam;
        const double tmax = coh_fn(kap) - tn_tr * p.tan_phi;
        if (tmax <= 0.0)
        {
          dgam = tau_tr / p.kt;
          break;
        }
        const double G = tau_tr - p.kt * dgam - tmax;
        if (std::abs(G) <= 1e-14 * std::max(tau_tr, p.c0)) break;
        const double dG = -p.kt - dcoh_fn(kap);
        dgam -= G / dG;
        if (dgam < 0.0) dgam = 0.0;
      }
    }
    else
    {
      dgam = phi_tr / p.kt;
    }

    const double kap_new = prev.kappa + dgam;
    const double c_new   = coh_fn(kap_new);
    const double Hc_new  = dcoh_fn(kap_new);
    const double tau_new = std::max(0.0, c_new - tn_tr * p.tan_phi);

    out.t_loc[1] = tau_new * m1;
    out.t_loc[2] = tau_new * m2;
    out.dt_loc[1] = out.t_loc[1] - t0_loc[1];
    out.dt_loc[2] = out.t_loc[2] - t0_loc[2];
    out.trial.gp_t[0] = prev.gp_t[0] + dgam * m1;
    out.trial.gp_t[1] = prev.gp_t[1] + dgam * m2;
    out.trial.kappa   = kap_new;
    out.ddiss = tau_new * dgam;
    out.trial.diss = prev.diss + out.ddiss;
    out.slip_mag = std::hypot(out.trial.gp_t[0], out.trial.gp_t[1]);

    // Exact consistent algorithmic tangent (nonsymmetric d(t_t)/d(g_n) + exact slip-weakening Hc_new!)
    if (tau_new > 0.0)
    {
      const double denom = p.kt + Hc_new;
      const double dtau_dgn = -p.tan_phi * p.kn * (p.kt / denom);
      out.D_loc[1][0] = dtau_dgn * m1;
      out.D_loc[2][0] = dtau_dgn * m2;
      const double kr_rad = (p.kt * Hc_new) / denom;       // exact softening slope along m_hat
      const double kr_tan = p.kt * (tau_new / tau_tr);     // exact secant stiffness perpendicular to m_hat
      out.D_loc[1][1] = kr_rad * m1 * m1 + kr_tan * (1.0 - m1 * m1) + k_reg;
      out.D_loc[1][2] = (kr_rad - kr_tan) * m1 * m2;
      out.D_loc[2][1] = (kr_rad - kr_tan) * m2 * m1;
      out.D_loc[2][2] = kr_rad * m2 * m2 + kr_tan * (1.0 - m2 * m2) + k_reg;
    }
    else
    {
      out.D_loc[1][1] = k_reg;
      out.D_loc[2][2] = k_reg;
    }
  }
}

// Startup self-check: central-FD tangent check across stick, slip-softening, open-softening, and pure Coulomb
inline void verify_interface_mc_tangent(int rank)
{
  IFParams p;
  p.kn = 2.0e11; p.kt = 2.0e11; p.c0 = 1.5e6; p.c_res = 0.0; p.phi_deg = 60.0; p.dc = 2.0e-3;
  p.finalize();

  auto check = [&](const char* name, const IFParams& pp, const double g[3], const double t0[3], const IFGPState& st) {
    IFEval base;
    evaluate_interface_mc(pp, g, t0, st, base);
    double D_fd[3][3];
    const double h = 1e-9;
    for (int j = 0; j < 3; ++j)
    {
      double gp[3] = {g[0], g[1], g[2]}, gm[3] = {g[0], g[1], g[2]};
      gp[j] += h; gm[j] -= h;
      IFEval ep, em;
      evaluate_interface_mc(pp, gp, t0, st, ep);
      evaluate_interface_mc(pp, gm, t0, st, em);
      for (int i = 0; i < 3; ++i) D_fd[i][j] = (ep.t_loc[i] - em.t_loc[i]) / (2.0 * h);
    }
    double err = 0.0, nrm = 0.0;
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
      {
        err += (base.D_loc[i][j] - D_fd[i][j]) * (base.D_loc[i][j] - D_fd[i][j]);
        nrm += D_fd[i][j] * D_fd[i][j];
      }
    const double rel = std::sqrt(err) / std::max(std::sqrt(nrm), 1.0);
    if (rank == 0)
      std::cout << "  [IF-MC] FD tangent check " << name << ": rel_err = " << rel
                << " (open=" << base.opened << ", slip=" << base.slipped << ")" << std::endl;
    if (rel > 1e-6)
      throw std::runtime_error(std::string("Interface MC tangent check failed: ") + name);
  };

  IFGPState st;
  const double t0_comp[3] = {-2.0e6, 0.3e6, -0.2e6};
  const double g_stick[3] = {-1e-6, 2e-6, -1e-6};
  const double g_slip[3]  = {-1e-6, 4e-5, -2e-5};
  const double g_open[3]  = {+5e-5, 1e-5, -1e-5};
  check("MC_STICK", p, g_stick, t0_comp, st);
  check("MC_SLIP_SOFTEN", p, g_slip, t0_comp, st);
  check("MC_OPEN_SOFTEN", p, g_open, t0_comp, st);
  IFParams p_coul = p; p_coul.c0 = 0.0; p_coul.c_res = 0.0; p_coul.dc = 0.0;
  check("MC_PURE_COULOMB", p_coul, g_slip, t0_comp, st);
}

// Q4 zero-thickness interface element record (4 Gauss points, 24 DOFs: 12 dam + 12 rock)
struct IFQ4Elem
{
  // Ordering of DOFs: [dam_n0_x..z, ..., dam_n3_x..z, rock_n0_x..z, ..., rock_n3_x..z]
  // i.e. 12 dam DOFs followed by 12 rock DOFs!
  int64_t g_dofs[24] = {};
  int loc_idx[24] = {};
  double n_vec[3] = {};   // unit outward normal (rock -> dam)
  double t1_vec[3] = {};  // unit tangent 1
  double t2_vec[3] = {};  // unit tangent 2
  double gp_w[4] = {};    // J_surf * w_q [m^2] at 2x2 Gauss points
  double t0[4][3] = {};   // Stage-0 static local traction (t_n0, t_t1_0, t_t2_0) at 4 GPs
  IFGPState state_n[4];
  IFGPState state_tr[4];
};

// Q4 shape functions at 2x2 Gauss points
inline void q4_gp_shapes(double N[4][4])
{
  const double s = 1.0 / std::sqrt(3.0);
  const double xi[4]  = {-s, +s, +s, -s};
  const double eta[4] = {-s, -s, +s, +s};
  for (int q = 0; q < 4; ++q)
  {
    N[q][0] = 0.25 * (1.0 - xi[q]) * (1.0 - eta[q]);
    N[q][1] = 0.25 * (1.0 + xi[q]) * (1.0 - eta[q]);
    N[q][2] = 0.25 * (1.0 + xi[q]) * (1.0 + eta[q]);
    N[q][3] = 0.25 * (1.0 - xi[q]) * (1.0 + eta[q]);
  }
}
} // namespace carl_nl
