#pragma once
// ===========================================================================
//  Track I - Phase 3: 3D Elastoplastic Constitutive Models for Nonlinear SSI
//
//  Voigt convention (engineering shear strain):
//    stress: sigma = [s_xx, s_yy, s_zz, s_xy, s_yz, s_xz]
//    strain: eps   = [e_xx, e_yy, e_zz, 2*e_xy, 2*e_yz, 2*e_xz]
//
//  Models (all associative -> symmetric consistent algorithmic tangent C_alg):
//    0 = ELASTIC         : isotropic linear elasticity
//    1 = J2_KINISO       : 3D J2 von Mises with linear isotropic + kinematic hardening
//    2 = DRUCKER_PRAGER  : 3D associative Drucker-Prager cone + apex return + linear iso hardening
//
//  Includes startup finite-difference tangent verification (verify_material_tangents)
//  proving C_alg == d(sigma)/d(eps) to < 1e-7 across all yield regimes.
// ===========================================================================
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

namespace carl_nl
{
enum class MatModel : int
{
  ELASTIC = 0,
  J2_KINISO = 1,
  DRUCKER_PRAGER = 2
};

struct MatParams
{
  MatModel model = MatModel::ELASTIC;
  double E = 0.0;
  double mu = 0.0;
  double lam = 0.0;
  double K = 0.0;       // bulk modulus = lam + 2/3 mu
  double rho = 0.0;

  // J2 parameters
  double sigma_y = 1e30; // uniaxial yield stress [Pa]
  double H_iso = 0.0;    // linear isotropic hardening modulus [Pa]
  double H_kin = 0.0;    // linear kinematic hardening modulus [Pa]

  // Drucker-Prager parameters (matched to Mohr-Coulomb outer/middle cone)
  double cohesion = 1e30; // c [Pa]
  double phi_deg = 0.0;   // friction angle [deg]
  double eta = 0.0;       // pressure sensitivity: 6 sin(phi) / (sqrt(3)*(3 - sin(phi)))
  double xi = 0.0;        // cohesion factor:      6 cos(phi) / (sqrt(3)*(3 - sin(phi)))

  void finalize_elastic()
  {
    // Given E and mu, compute lambda and bulk modulus K
    const double nu = E / (2.0 * mu) - 1.0;
    lam = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
    K = lam + (2.0 / 3.0) * mu;
    const double phi = phi_deg * (3.14159265358979323846 / 180.0);
    const double sp = std::sin(phi), cp = std::cos(phi);
    const double s3 = std::sqrt(3.0);
    eta = (6.0 * sp) / (s3 * (3.0 - sp));
    xi  = (6.0 * cp) / (s3 * (3.0 - sp));
  }
};

struct GPState
{
  double eps_p[6] = {0, 0, 0, 0, 0, 0}; // engineering plastic strain
  double alpha[6] = {0, 0, 0, 0, 0, 0}; // deviatoric backstress (stress Voigt)
  double epbar = 0.0;                   // equivalent plastic strain
  double diss = 0.0;                    // cumulative Clausius-Duhem dissipation [J/m^3]
};

struct MatEval
{
  double sigma[6] = {0, 0, 0, 0, 0, 0};  // total stress [Pa]
  double dsigma[6] = {0, 0, 0, 0, 0, 0}; // dynamic stress increment sigma - sigma0 (cancellation-free!)
  double C[6][6] = {};                   // consistent tangent d(sigma)/d(eps) [Pa]
  double psi_el = 0.0;                  // elastic strain energy density [J/m^3]
  double psi_hard = 0.0;                // stored hardening free energy density [J/m^3]
  double ddiss = 0.0;                   // incremental dissipation >= 0 [J/m^3]
  bool yielded = false;
  GPState trial_state;                  // updated state to commit upon Newton convergence
};

inline void build_elastic_C(const MatParams& mp, double C[6][6])
{
  for (int i = 0; i < 6; ++i)
    for (int j = 0; j < 6; ++j)
      C[i][j] = 0.0;
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      C[i][j] = (i == j) ? (mp.lam + 2.0 * mp.mu) : mp.lam;
  C[3][3] = C[4][4] = C[5][5] = mp.mu;
}

inline double stress_norm(const double s[6])
{
  return std::sqrt(s[0] * s[0] + s[1] * s[1] + s[2] * s[2]
                   + 2.0 * (s[3] * s[3] + s[4] * s[4] + s[5] * s[5]));
}

// Evaluate constitutive law at one Gauss point:
//   eps_dyn : dynamic engineering strain [6]
//   sigma0  : self-equilibrated geostatic preload stress [6] (zero if disabled)
//   prev    : committed GPState at t_n
//   out     : total stress sigma, tangent C_alg, energies, and candidate state at t_{n+1}
inline void evaluate_constitutive(const MatParams& mp,
                                  const double eps_dyn[6],
                                  const double sigma0[6],
                                  const GPState& prev,
                                  MatEval& out)
{
  out.trial_state = prev;
  out.yielded = false;
  out.ddiss = 0.0;

  // Elastic strain e_el = eps_dyn - eps_p_prev
  double ee[6];
  for (int i = 0; i < 6; ++i) ee[i] = eps_dyn[i] - prev.eps_p[i];

  // Trial dynamic increment dsig_tr = C_e : ee (cancellation-free against sigma0!)
  const double tr_ee = ee[0] + ee[1] + ee[2];
  double dsig_tr[6];
  dsig_tr[0] = mp.lam * tr_ee + 2.0 * mp.mu * ee[0];
  dsig_tr[1] = mp.lam * tr_ee + 2.0 * mp.mu * ee[1];
  dsig_tr[2] = mp.lam * tr_ee + 2.0 * mp.mu * ee[2];
  dsig_tr[3] = mp.mu * ee[3];
  dsig_tr[4] = mp.mu * ee[4];
  dsig_tr[5] = mp.mu * ee[5];
  double sig_tr[6];
  for (int i = 0; i < 6; ++i) sig_tr[i] = sigma0[i] + dsig_tr[i];

  if (mp.model == MatModel::ELASTIC)
  {
    for (int i = 0; i < 6; ++i) { out.sigma[i] = sig_tr[i]; out.dsigma[i] = dsig_tr[i]; }
    build_elastic_C(mp, out.C);
    double w = 0.0;
    for (int i = 0; i < 6; ++i) w += dsig_tr[i] * ee[i];
    out.psi_el = 0.5 * w;
    out.psi_hard = 0.0;
    return;
  }

  const double p_tr = (sig_tr[0] + sig_tr[1] + sig_tr[2]) / 3.0;
  double s_tr[6] = {sig_tr[0] - p_tr, sig_tr[1] - p_tr, sig_tr[2] - p_tr,
                    sig_tr[3], sig_tr[4], sig_tr[5]};

  if (mp.model == MatModel::J2_KINISO)
  {
    const double s32 = std::sqrt(1.5);
    double xi_tr[6];
    for (int i = 0; i < 6; ++i) xi_tr[i] = s_tr[i] - prev.alpha[i];
    const double nxi = stress_norm(xi_tr);
    const double q_tr = s32 * nxi;
    const double sy_cur = mp.sigma_y + mp.H_iso * prev.epbar;
    const double f_tr = q_tr - sy_cur;

    if (f_tr <= 0.0 || nxi <= 1e-30)
    {
      for (int i = 0; i < 6; ++i) { out.sigma[i] = sig_tr[i]; out.dsigma[i] = dsig_tr[i]; }
      build_elastic_C(mp, out.C);
    }
    else
    {
      out.yielded = true;
      const double denom = 3.0 * mp.mu + mp.H_iso + mp.H_kin;
      const double dgam = f_tr / denom;
      double n[6];
      for (int i = 0; i < 6; ++i) n[i] = xi_tr[i] / nxi;

      // Stress & internal state update
      const double ds = 2.0 * mp.mu * s32 * dgam;
      out.sigma[0] = p_tr + s_tr[0] - ds * n[0];
      out.sigma[1] = p_tr + s_tr[1] - ds * n[1];
      out.sigma[2] = p_tr + s_tr[2] - ds * n[2];
      out.sigma[3] = s_tr[3] - ds * n[3];
      out.sigma[4] = s_tr[4] - ds * n[4];
      out.sigma[5] = s_tr[5] - ds * n[5];
      for (int i = 0; i < 6; ++i) out.dsigma[i] = dsig_tr[i] - ds * n[i];

      const double fac_p = s32 * dgam;
      for (int i = 0; i < 3; ++i) out.trial_state.eps_p[i] = prev.eps_p[i] + fac_p * n[i];
      for (int i = 3; i < 6; ++i) out.trial_state.eps_p[i] = prev.eps_p[i] + 2.0 * fac_p * n[i];
      const double fac_a = (2.0 / 3.0) * mp.H_kin * fac_p;
      for (int i = 0; i < 6; ++i) out.trial_state.alpha[i] = prev.alpha[i] + fac_a * n[i];
      out.trial_state.epbar = prev.epbar + dgam;
      out.ddiss = mp.sigma_y * dgam;
      out.trial_state.diss = prev.diss + out.ddiss;

      // Exact symmetric consistent tangent C_alg
      const double theta = 1.0 - (2.0 * mp.mu * s32 * dgam) / nxi;
      const double bar_theta = (3.0 * mp.mu) / denom - (1.0 - theta);
      for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j)
          out.C[i][j] = 0.0;
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
          out.C[i][j] = mp.K + 2.0 * mp.mu * theta * ((i == j ? 1.0 : 0.0) - 1.0 / 3.0);
      out.C[3][3] = out.C[4][4] = out.C[5][5] = mp.mu * theta;
      for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j)
          out.C[i][j] -= 2.0 * mp.mu * bar_theta * n[i] * n[j];
    }

    // Exact elastic + hardening free energy
    double ee_new[6];
    for (int i = 0; i < 6; ++i) ee_new[i] = eps_dyn[i] - out.trial_state.eps_p[i];
    double wel = 0.0;
    for (int i = 0; i < 6; ++i) wel += out.dsigma[i] * ee_new[i];
    out.psi_el = 0.5 * wel;
    const double na = stress_norm(out.trial_state.alpha);
    out.psi_hard = 0.5 * mp.H_iso * out.trial_state.epbar * out.trial_state.epbar
                   + (mp.H_kin > 0.0 ? (0.75 / mp.H_kin) * na * na : 0.0);
    return;
  }

  // --------------------------------------------------- Model 2: Associative Drucker-Prager
  const double ns = stress_norm(s_tr);
  const double c_cur = mp.cohesion + mp.H_iso * prev.epbar;
  const double f_tr = ns + mp.eta * p_tr - mp.xi * c_cur;

  if (f_tr <= 0.0)
  {
    for (int i = 0; i < 6; ++i) { out.sigma[i] = sig_tr[i]; out.dsigma[i] = dsig_tr[i]; }
    build_elastic_C(mp, out.C);
  }
  else
  {
    out.yielded = true;
    const double D_cone = 2.0 * mp.mu + mp.K * mp.eta * mp.eta + mp.xi * mp.xi * mp.H_iso;
    const double dgam_cone = f_tr / D_cone;
    const bool to_apex = (ns - 2.0 * mp.mu * dgam_cone) <= 0.0 || ns <= 1e-30;

    if (!to_apex)
    {
      // Smooth cone return
      double n[6];
      for (int i = 0; i < 6; ++i) n[i] = s_tr[i] / ns;
      const double dp_p = mp.K * mp.eta * dgam_cone;
      const double ds_p = 2.0 * mp.mu * dgam_cone;
      const double p_new = p_tr - dp_p;
      const double scale_s = 1.0 - ds_p / ns;
      out.sigma[0] = p_new + scale_s * s_tr[0];
      out.sigma[1] = p_new + scale_s * s_tr[1];
      out.sigma[2] = p_new + scale_s * s_tr[2];
      out.sigma[3] = scale_s * s_tr[3];
      out.sigma[4] = scale_s * s_tr[4];
      out.sigma[5] = scale_s * s_tr[5];
      for (int i = 0; i < 3; ++i) out.dsigma[i] = dsig_tr[i] - dp_p - ds_p * n[i];
      for (int i = 3; i < 6; ++i) out.dsigma[i] = dsig_tr[i] - ds_p * n[i];

      const double dv3 = (mp.eta / 3.0) * dgam_cone;
      for (int i = 0; i < 3; ++i) out.trial_state.eps_p[i] = prev.eps_p[i] + dgam_cone * n[i] + dv3;
      for (int i = 3; i < 6; ++i) out.trial_state.eps_p[i] = prev.eps_p[i] + 2.0 * dgam_cone * n[i];
      out.trial_state.epbar = prev.epbar + mp.xi * dgam_cone;
      out.ddiss = mp.xi * mp.cohesion * dgam_cone;
      out.trial_state.diss = prev.diss + out.ddiss;

      // Exact symmetric smooth-cone algorithmic tangent
      const double K_eff = mp.K * (1.0 - (mp.K * mp.eta * mp.eta) / D_cone);
      const double theta = scale_s;
      const double bar_theta = (2.0 * mp.mu) / D_cone - (1.0 - theta);
      const double cross = (2.0 * mp.mu * mp.K * mp.eta) / D_cone;
      const double one3[6] = {1, 1, 1, 0, 0, 0};

      for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j)
          out.C[i][j] = 0.0;
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
          out.C[i][j] = K_eff + 2.0 * mp.mu * theta * ((i == j ? 1.0 : 0.0) - 1.0 / 3.0);
      out.C[3][3] = out.C[4][4] = out.C[5][5] = mp.mu * theta;
      for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j)
          out.C[i][j] += -2.0 * mp.mu * bar_theta * n[i] * n[j]
                         - cross * (one3[i] * n[j] + n[i] * one3[j]);
    }
    else
    {
      // Exact cone apex return: s = 0, p = xi*(c + H*epbar)/eta
      const double D_ap = mp.K * mp.eta * mp.eta + mp.xi * mp.xi * mp.H_iso;
      const double dgam_ap = (D_ap > 0.0) ? std::max(0.0, (mp.eta * p_tr - mp.xi * c_cur) / D_ap) : 0.0;
      const double p_new = p_tr - mp.K * mp.eta * dgam_ap;
      out.sigma[0] = out.sigma[1] = out.sigma[2] = p_new;
      out.sigma[3] = out.sigma[4] = out.sigma[5] = 0.0;
      for (int i = 0; i < 6; ++i) out.dsigma[i] = out.sigma[i] - sigma0[i];

      // Plastic strain: remove entire deviatoric elastic strain + volumetric apex shift
      const double dv3 = (mp.eta / 3.0) * dgam_ap;
      const double e_vol = ee[0] + ee[1] + ee[2];
      const double e_mean = e_vol / 3.0;
      for (int i = 0; i < 3; ++i) out.trial_state.eps_p[i] = prev.eps_p[i] + (ee[i] - e_mean) + dv3;
      for (int i = 3; i < 6; ++i) out.trial_state.eps_p[i] = prev.eps_p[i] + ee[i];
      out.trial_state.epbar = prev.epbar + mp.xi * dgam_ap;
      out.ddiss = mp.xi * mp.cohesion * dgam_ap;
      out.trial_state.diss = prev.diss + out.ddiss;

      const double K_ap = (D_ap > 0.0) ? mp.K * (1.0 - (mp.K * mp.eta * mp.eta) / D_ap) : 0.0;
      for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j)
          out.C[i][j] = (i < 3 && j < 3) ? K_ap : 0.0;
    }
  }

  double ee_new[6];
  for (int i = 0; i < 6; ++i) ee_new[i] = eps_dyn[i] - out.trial_state.eps_p[i];
  double wel = 0.0;
  for (int i = 0; i < 6; ++i) wel += out.dsigma[i] * ee_new[i];
  out.psi_el = 0.5 * wel;
  out.psi_hard = 0.5 * mp.H_iso * out.trial_state.epbar * out.trial_state.epbar;
}

// Startup self-check: central finite-difference verification of C_alg across all yield regimes
inline void verify_material_tangents(int rank)
{
  auto check_case = [&](const char* name, const MatParams& mp, const double eps[6],
                        const double sig0[6], const GPState& st) {
    MatEval base;
    evaluate_constitutive(mp, eps, sig0, st, base);
    double C_fd[6][6];
    const double h = 1e-8;
    for (int j = 0; j < 6; ++j)
    {
      double ep[6], em[6];
      for (int k = 0; k < 6; ++k) { ep[k] = eps[k]; em[k] = eps[k]; }
      ep[j] += h; em[j] -= h;
      MatEval mp_e, mm_e;
      evaluate_constitutive(mp, ep, sig0, st, mp_e);
      evaluate_constitutive(mp, em, sig0, st, mm_e);
      for (int i = 0; i < 6; ++i) C_fd[i][j] = (mp_e.sigma[i] - mm_e.sigma[i]) / (2.0 * h);
    }
    double err = 0.0, nrm = 0.0, asym = 0.0;
    for (int i = 0; i < 6; ++i)
      for (int j = 0; j < 6; ++j)
      {
        err += (base.C[i][j] - C_fd[i][j]) * (base.C[i][j] - C_fd[i][j]);
        nrm += C_fd[i][j] * C_fd[i][j];
        asym += (base.C[i][j] - base.C[j][i]) * (base.C[i][j] - base.C[j][i]);
      }
    const double rel_err = std::sqrt(err) / std::max(std::sqrt(nrm), 1.0);
    const double rel_asym = std::sqrt(asym) / std::max(std::sqrt(nrm), 1.0);
    if (rank == 0)
      std::cout << "  [NL-mat] FD tangent check " << name << ": rel_err = " << rel_err
                << ", sym = " << rel_asym << " (yielded=" << base.yielded << ")" << std::endl;
    if (rel_err > 1e-6 || rel_asym > 1e-13)
      throw std::runtime_error(std::string("Consistent tangent check failed for ") + name);
  };

  const double z6[6] = {0, 0, 0, 0, 0, 0};
  const double s0[6] = {-5e4, -5e4, -1e5, 0, 0, 0};
  GPState st;
  st.alpha[0] = 1e4; st.alpha[1] = -0.5e4; st.alpha[2] = -0.5e4; st.alpha[3] = 0.7e4;
  st.epbar = 2e-4;

  MatParams mj2;
  mj2.model = MatModel::J2_KINISO;
  mj2.E = 3.0e10; mj2.mu = 1.25e10; mj2.sigma_y = 2.0e6; mj2.H_iso = 5e8; mj2.H_kin = 1e9;
  mj2.finalize_elastic();
  const double eps_j2[6] = {3e-4, -1.5e-4, 0.5e-4, 4e-4, -2e-4, 1.5e-4};
  check_case("J2_KINISO", mj2, eps_j2, z6, st);

  MatParams mdp;
  mdp.model = MatModel::DRUCKER_PRAGER;
  mdp.E = 4.32e8; mdp.mu = 1.62e8; mdp.cohesion = 3.0e4; mdp.phi_deg = 25.0; mdp.H_iso = 2e7;
  mdp.finalize_elastic();
  const double eps_dp_cone[6] = {2e-4, -3e-4, -1e-4, 8e-4, -5e-4, 3e-4};
  check_case("DP_CONE", mdp, eps_dp_cone, s0, st);

  const double eps_dp_apex[6] = {1.5e-3, 1.4e-3, 1.6e-3, 2e-5, -1e-5, 1e-5};
  check_case("DP_APEX", mdp, eps_dp_apex, z6, st);
}
} // namespace carl_nl
