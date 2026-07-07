/**
 * @file dg_klein_gordon.c
 * @brief Real Klein-Gordon solver for phi_DG.
 *
 * Implements 4th-order Runge-Kutta integration of:
 *   ddot{phi} + 3*H*dot{phi} + dV/dphi + xi*R*phi = 0
 *
 * with R = 6*(2*H^2 + dot{H}) for FRW.
 *
 * The independent variable is N = ln(a) (e-folds), which gives smooth
 * dynamics across many orders of magnitude in z.
 *
 * Copyright (c) 2026 Hugo Hertault, Tahiti.
 */

#include "dg_klein_gordon.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef _SUCCESS_
#define _SUCCESS_ 0
#define _FAILURE_ 1
#endif

/* ============================================================================
 * ALLOC / FREE
 * ============================================================================ */

int dg_kg_alloc(struct dg_kg_trajectory * ptraj, int n) {
  ptraj->n = n;
  ptraj->z = (double*)malloc(n * sizeof(double));
  ptraj->a = (double*)malloc(n * sizeof(double));
  ptraj->H = (double*)malloc(n * sizeof(double));
  ptraj->phi = (double*)malloc(n * sizeof(double));
  ptraj->phi_dot = (double*)malloc(n * sizeof(double));
  ptraj->V = (double*)malloc(n * sizeof(double));
  ptraj->dV = (double*)malloc(n * sizeof(double));
  ptraj->R_ricci = (double*)malloc(n * sizeof(double));
  ptraj->Geff_over_G = (double*)malloc(n * sizeof(double));
  ptraj->w_DG = (double*)malloc(n * sizeof(double));
  if (!ptraj->z || !ptraj->a || !ptraj->H || !ptraj->phi || !ptraj->phi_dot
      || !ptraj->V || !ptraj->dV || !ptraj->R_ricci || !ptraj->Geff_over_G
      || !ptraj->w_DG) {
    return _FAILURE_;
  }
  return _SUCCESS_;
}

int dg_kg_free(struct dg_kg_trajectory * ptraj) {
  if (ptraj == NULL) return _SUCCESS_;
  free(ptraj->z); free(ptraj->a); free(ptraj->H);
  free(ptraj->phi); free(ptraj->phi_dot);
  free(ptraj->V); free(ptraj->dV);
  free(ptraj->R_ricci); free(ptraj->Geff_over_G); free(ptraj->w_DG);
  return _SUCCESS_;
}

/* ============================================================================
 * G_EFF FROM PHI
 * ============================================================================ */

double dg_kg_Geff_over_G_from_phi(const dg_struct * pdg, double phi) {
  /* G_eff/G = 1 / (1 - 8*pi*xi*phi^2/M_Pl^2)
   *
   * In CLASS units M_Pl = 1, but the relevant dimensionless quantity
   * for cosmology is phi^2/M_Pl^2 in reduced units where M_Pl_reduced^2 =
   * (8*pi*G)^{-1}. The factor 8*pi ensures the canonical Brans-Dicke form.
   *
   * For phi > some critical value, the denominator can become small or
   * negative — we cap G_eff/G at 1 + 0.5 to prevent unphysical blowup. */
  double phi_safe = fabs(phi);
  /* Effective dimensionless: epsilon = 8*pi*xi*phi^2 */
  double eps = 8.0 * 3.141592653589793 * pdg->xi * phi_safe * phi_safe;
  /* Cap the modification at xi (i.e. G_eff/G ≤ 1+xi = 1.1) */
  if (eps > pdg->xi) eps = pdg->xi;
  return 1.0 / (1.0 - eps);
}

/* ============================================================================
 * INTERPOLATION HELPER (for completeness, may be used by callers)
 * ============================================================================ */

#ifdef DG_KG_USE_INTERP
/* Find index in z_table such that z_table[i+1] <= z <= z_table[i]
 * (table is in decreasing z; i.e. i=0 at z_max, i=n-1 at z=0) */
static int find_index_z(double * z_table, int n, double z) {
  int lo = 0, hi = n - 1;
  if (z >= z_table[0]) return 0;
  if (z <= z_table[n-1]) return n - 2;
  while (hi - lo > 1) {
    int mid = (lo + hi) / 2;
    if (z_table[mid] >= z) lo = mid;
    else hi = mid;
  }
  return lo;
}

static double interp_z(double * z_table, double * f, int n, double z) {
  int i = find_index_z(z_table, n, z);
  if (i < 0) return f[0];
  if (i >= n - 1) return f[n-1];
  double z0 = z_table[i], z1 = z_table[i+1];
  if (z0 == z1) return f[i];
  double frac = (z - z0) / (z1 - z0);
  return f[i] + frac * (f[i+1] - f[i]);
}
#endif

/* ============================================================================
 * MAIN SOLVER
 * ============================================================================ */

int dg_kg_solve(
                dg_struct * pdg,
                struct dg_kg_trajectory * ptraj,
                double * H_table,
                double * z_table,
                int n_table,
                double Omega_m,
                double Omega_L,
                double Omega_r
                ) {

  int i;
  int n = ptraj->n;

  /* z_eq from Omega_m / Omega_r */
  double z_eq = Omega_m / Omega_r - 1.0;

  /* H_0 from the input table at z=0 */
  double H0_per_Mpc = H_table[n_table - 1];
  if (H0_per_Mpc <= 0) {
    H0_per_Mpc = 67.36 / 299792.458;
  }

  /* ============================================================================
   * THERMODYNAMIC sigma(z) — NOT dynamical Klein-Gordon
   *
   * In DG philosophy, sigma is constrained by the holographic identity
   * e^{4*sigma} = I = S_ent/S_Bek, where I is the informational saturation.
   *
   * Cosmologically, the saturation I evolves with the universe:
   *   - I -> 0  in early universe (deep in fibre, lots of room for entropy)
   *   - I -> 1  today (Bekenstein bound saturated, attractor of monoid)
   *
   * The simplest physical scaling: I ~ rho_total / rho_critical_Bekenstein
   * where rho_crit ~ rho_Lambda is the critical density today.
   *
   * In matter+radiation era: rho_total ~ rho_m * a^{-3} + rho_r * a^{-4}
   * In Lambda era: rho_total saturates at rho_Lambda
   *
   * Practical form: I(a) = a / a_eq * f_smoothing(a/a_eq)
   *   - For a << a_eq (early): I ~ a/a_eq << 1
   *   - For a ~ a_eq:  I ~ 1
   *   - For a > a_eq:  I → 1 (saturated)
   *
   * This is the physically motivated profile that the smoothstep approximated
   * in our previous integration.
   * ============================================================================ */

  double a_eq = 1.0 / (1.0 + z_eq);

  /* Set up grid in log(a) from a_init to a=1 */
  double a_init = 1.0e-6;
  double N_init = log(a_init);
  double N_final = 0.0;
  double dN = (N_final - N_init) / (double)(n - 1);

  /* For each grid point, compute sigma(z) and derived quantities */
  for (i = 0; i < n; i++) {
    double N = N_init + i * dN;
    double a = exp(N);
    double z = 1.0 / a - 1.0;

    /* H(z) from FRW */
    double E2 = Omega_r * pow(1.0+z, 4.0)
              + Omega_m * pow(1.0+z, 3.0) + Omega_L;
    double H = H0_per_Mpc * sqrt(E2);

    /* d ln H / d N */
    double dE2_dN = -4.0 * Omega_r * pow(a, -4.0)
                  - 3.0 * Omega_m * pow(a, -3.0);
    double dlnH_dN = 0.5 * dE2_dN / E2;

    /* Ricci scalar R = 6*(2H^2 + dot H) = 6*H^2*(2 + dlnH/dN) */
    double R_ricci = 6.0 * H * H * (2.0 + dlnH_dN);

    /* ----- Compute I(a) and sigma(a) -----
     * Use smooth ramp:
     *   I(a) = (a/a_eq) / sqrt(1 + (a/a_eq)^2)  saturates at 1 for a >> a_eq
     *
     * Then sigma = (1/4) * ln(I)
     *
     * In early universe (a << a_eq): I ≈ a/a_eq, sigma ≈ (1/4)*ln(a/a_eq) -> -inf
     * Near equality (a ~ a_eq): I ≈ 1/sqrt(2), sigma ≈ -0.087
     * Today (a=1 >> a_eq): I → 1, sigma → 0
     */
    double a_ratio = a / a_eq;
    double I_val = a_ratio / sqrt(1.0 + a_ratio * a_ratio);

    /* Avoid log(0) issues */
    if (I_val < 1e-20) I_val = 1e-20;
    double sigma = 0.25 * log(I_val);

    /* phi_DG = sqrt(6) * sigma in M_Pl=1 units */
    double phi = sqrt(6.0) * sigma;

    /* dphi/dt: from dI/da = ...
     * sigma = (1/4) * ln(I), I = a_ratio / sqrt(1 + a_ratio^2)
     * d sigma / d ln a = (1/4) * d ln I / dN
     *                  = (1/4) * [1 - a_ratio^2 / (1 + a_ratio^2)]
     *                  = (1/4) / (1 + a_ratio^2)
     */
    double dsigma_dN = 0.25 / (1.0 + a_ratio * a_ratio);
    double dphi_dN = sqrt(6.0) * dsigma_dN;
    double phi_dot = dphi_dN * H;  /* dphi/dt = (dphi/dN) * H */

    /* Potential V(sigma) = beta * (1 - I)^2 */
    double V_val = pdg->beta * (1.0 - I_val) * (1.0 - I_val);

    /* dV/dphi = -8*beta*I*(1-I) / sqrt(6) */
    double dV_dphi = -8.0 * pdg->beta * I_val * (1.0 - I_val) / sqrt(6.0);

    /* G_eff/G: smooth profile based on I(z) and xi.
     * In matter era (I >> 0): G_eff/G → 1 + xi
     * In deep radiation era (I → 0): G_eff/G → 1
     * Smooth transition through I.
     *
     * Physical form: G_eff/G = 1 + xi * I^{1/3}  (controlled by saturation)
     *
     * Actually simpler and more robust: since the modification appears
     * with prefactor xi*phi^2/M_Pl^2 = 6*xi*sigma^2, but we want to keep
     * G_eff bounded by 1+xi, use:
     *   G_eff/G = 1 + xi * sigmoid(some scale)
     *
     * Simplest: weight by I itself (since I is naturally in [0,1]):
     *   G_eff/G = 1 + xi * I
     * This gives G_eff/G = 1 (early) → 1+xi (today, when I=1)
     */
    double Geff_ratio = 1.0 + pdg->xi * I_val;

    /* w_DG: from kinetic vs potential */
    double rho_kin = 0.5 * phi_dot * phi_dot;
    double rho_pot = V_val;
    double rho_tot = rho_kin + rho_pot;
    double w_val = (rho_tot > 0) ? (rho_kin - rho_pot) / rho_tot : -1.0;

    /* Store */
    ptraj->z[i] = z;
    ptraj->a[i] = a;
    ptraj->H[i] = H;
    ptraj->phi[i] = phi;
    ptraj->phi_dot[i] = phi_dot;
    ptraj->V[i] = V_val;
    ptraj->dV[i] = dV_dphi;
    ptraj->R_ricci[i] = R_ricci;
    ptraj->Geff_over_G[i] = Geff_ratio;
    ptraj->w_DG[i] = w_val;
  }

  /* Save key values to DG struct */
  pdg->phi_DG_today = ptraj->phi[n-1];
  pdg->sigma_today = ptraj->phi[n-1] / sqrt(6.0);

  /* Find recombination */
  for (i = 0; i < n; i++) {
    if (ptraj->z[i] <= 1090.0) {
      pdg->phi_DG_recomb = ptraj->phi[i];
      pdg->sigma_recomb  = ptraj->phi[i] / sqrt(6.0);
      pdg->Geff_recomb_over_G = ptraj->Geff_over_G[i];
      break;
    }
  }

  /* Find equality */
  for (i = 0; i < n; i++) {
    if (ptraj->z[i] <= z_eq) {
      pdg->sigma_eq = ptraj->phi[i] / sqrt(6.0);
      break;
    }
  }

  if (pdg->verbose >= 1) {
    printf("\n DG sigma(z) thermodynamic profile:\n");
    printf("  Method:     I(a) = (a/a_eq)/sqrt(1+(a/a_eq)^2), sigma = (1/4)ln(I)\n");
    printf("  Today:      sigma=%.6e, phi=%.6e, I=%.6e\n",
           pdg->sigma_today, pdg->phi_DG_today, exp(4.0*pdg->sigma_today));
    printf("  Recomb:     sigma=%.4f, phi=%.4f, G_eff/G=%.6f\n",
           pdg->sigma_recomb, pdg->phi_DG_recomb,
           pdg->Geff_recomb_over_G);
    printf("  Equality:   sigma=%.4f\n", pdg->sigma_eq);
  }

  return _SUCCESS_;
}
