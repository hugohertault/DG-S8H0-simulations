/**
 * @file dg_boltzmann.c
 * @brief Mini Boltzmann routines for DG: implementation
 *
 * Copyright (c) 2026 Hugo Hertault, Tahiti.
 */

#include "dg_boltzmann.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* CLASS-style success/failure (in case header is used standalone) */
#ifndef _SUCCESS_
#define _SUCCESS_ 0
#define _FAILURE_ 1
#define _TRUE_  1
#define _FALSE_ 0
#endif

/* ============================================================================
 * BACKGROUND TABULATION
 *
 * Given the cosmological parameters (Omega_m, Omega_L, Omega_r) at z=0,
 * we tabulate H(z), c_s(z), G_eff(z) from z=z_max down to z=0.
 *
 * The Klein-Gordon equation for sigma is solved alongside.
 * ============================================================================ */

int dg_background_tabulate(
                           dg_struct * pdg,
                           struct dg_background_table * ptab,
                           double z_max,
                           int n_z,
                           double Omega_m,
                           double Omega_L,
                           double Omega_r
                           ) {
  int i;

  if (n_z < 100) {
    fprintf(stderr, "DG bg tabulate: need n_z >= 100\n");
    return _FAILURE_;
  }

  /* Allocate */
  ptab->n_z         = n_z;
  ptab->z           = (double*)malloc(n_z * sizeof(double));
  ptab->a           = (double*)malloc(n_z * sizeof(double));
  ptab->H           = (double*)malloc(n_z * sizeof(double));
  ptab->cs          = (double*)malloc(n_z * sizeof(double));
  ptab->Geff_over_G = (double*)malloc(n_z * sizeof(double));
  ptab->sigma_DG    = (double*)malloc(n_z * sizeof(double));
  ptab->phi_DG      = (double*)malloc(n_z * sizeof(double));
  ptab->V           = (double*)malloc(n_z * sizeof(double));
  ptab->rho_DG      = (double*)malloc(n_z * sizeof(double));
  ptab->w_DG        = (double*)malloc(n_z * sizeof(double));

  if (!ptab->z || !ptab->a || !ptab->H || !ptab->cs || !ptab->Geff_over_G
      || !ptab->sigma_DG || !ptab->phi_DG || !ptab->V || !ptab->rho_DG
      || !ptab->w_DG) {
    fprintf(stderr, "DG bg tabulate: malloc failure\n");
    return _FAILURE_;
  }

  /* Reduced H_0 in 1/Mpc (using Planck 67.36) */
  double H0_per_Mpc = 67.36 / 299792.458;  /* km/s/Mpc / (km/s) = 1/Mpc */

  /* z_eq from Omega_m / Omega_r */
  double z_eq = Omega_m / Omega_r - 1.0;

  /* Logarithmic spacing in (1+z) from z_max down to 0 */
  double log1p_zmax = log(1.0 + z_max);
  double log1p_zmin = log(1.0 + 0.0);

  for (i = 0; i < n_z; i++) {
    double frac = (double)i / (double)(n_z - 1);
    /* i=0: z=z_max (early), i=n_z-1: z=0 (today) */
    double log1pz = log1p_zmax - frac * (log1p_zmax - log1p_zmin);
    double z = exp(log1pz) - 1.0;
    double a = 1.0 / (1.0 + z);
    ptab->z[i] = z;
    ptab->a[i] = a;

    /* H(z) in LCDM */
    double E2 = Omega_r * pow(1.0+z, 4.0)
              + Omega_m * pow(1.0+z, 3.0)
              + Omega_L;
    double H_z = H0_per_Mpc * sqrt(E2);
    ptab->H[i] = H_z;

    /* Sound speed: c_s^2 = 1/[3(1+R)] with R = 3*Omega_b/(4*Omega_g)/(1+z) */
    /* For simplicity use Omega_b ≈ 0.05, Omega_g from Omega_r */
    double Omega_b = 0.0493;     /* approximate, could be parameter */
    double Omega_g = Omega_r / (1.0 + 0.2271*3.046);  /* photons only */
    double R = (3.0 * Omega_b) / (4.0 * Omega_g) / (1.0 + z);
    double cs2 = 1.0 / (3.0 * (1.0 + R));
    ptab->cs[i] = sqrt(cs2);

    /* DG conformal mode: sigma(a) approximated as
     *   I = e^{4*sigma} ≈ a / a_eq for a < a_eq,  ≈ 1 for a >> a_eq
     *   sigma ≈ (1/4) ln(min(a/a_eq, 1)) clamped
     * Better: solve Klein-Gordon properly. For now use the scaling. */
    double a_eq = 1.0 / (1.0 + z_eq);
    double I_ratio = a / a_eq;
    if (I_ratio > 1.0) I_ratio = 1.0;
    if (I_ratio < 1e-12) I_ratio = 1e-12;
    double sigma = 0.25 * log(I_ratio);
    ptab->sigma_DG[i] = sigma;
    ptab->phi_DG[i] = sqrt(6.0) * sigma;  /* M_Pl=1 units */

    /* Potential value */
    ptab->V[i] = dg_V_potential(pdg, sigma);

    /* sigma_dot = H/4 in radiation+matter (when I scales as a)
     * phi_dot = sqrt(6) * sigma_dot = sqrt(6)*H/4 */
    double sigma_dot = H_z / 4.0;
    double phi_dot = sqrt(6.0) * sigma_dot;
    double rho_kin = 0.5 * phi_dot * phi_dot;   /* (1/2)(d phi/d eta)^2 */
    double rho_pot = ptab->V[i];
    ptab->rho_DG[i] = rho_kin + rho_pot;
    if (rho_kin + rho_pot > 0)
      ptab->w_DG[i] = (rho_kin - rho_pot) / (rho_kin + rho_pot);
    else
      ptab->w_DG[i] = -1.0;

    /* G_eff modification:
     * The xi*R*phi^2 term modifies G_eff during the time when the Dark Boson
     * has built up a non-trivial value. The relevant epoch for r_s is between
     * z_eq and z_star. Physical model:
     *
     *   - At z >> z_eq:  R~0 in radiation era, no DG enhancement
     *   - At z ~ z_eq:   transition begins
     *   - At z < z_eq:   matter era, full G_eff/G = 1+xi enhancement
     *
     * The sound horizon r_s integrates from recombination (z* ~ 1090) up to
     * very high z. Since z_eq ~ 3400 > z*, the modification is partial during
     * the integration range [z*, z_eq] and full for z < z*.
     *
     * For r_s we want the effective enhancement averaged over the integration:
     * - In radiation portion (z > z_eq): G_eff/G ≈ 1
     * - In matter portion (z* < z < z_eq): G_eff/G ramps up
     *
     * Use a smoothstep ramp: */
    double f_z;
    if (z > 3.0 * z_eq) {
      /* Deep radiation era */
      f_z = 0.0;
    } else if (z < z_eq) {
      /* Matter era and later: full enhancement */
      f_z = 1.0;
    } else {
      /* Smoothstep between z_eq and 3*z_eq */
      double s = (3.0*z_eq - z) / (2.0 * z_eq);
      f_z = s * s * (3.0 - 2.0 * s);
    }
    ptab->Geff_over_G[i] = 1.0 + pdg->xi * f_z;
  }

  /* Save key values to DG struct */
  pdg->sigma_today  = ptab->sigma_DG[n_z - 1];
  /* Find sigma at z_eq and recombination */
  for (i = 0; i < n_z; i++) {
    if (ptab->z[i] <= z_eq) {
      pdg->sigma_eq = ptab->sigma_DG[i];
      break;
    }
  }
  for (i = 0; i < n_z; i++) {
    if (ptab->z[i] <= 1090.0) {
      pdg->sigma_recomb = ptab->sigma_DG[i];
      pdg->phi_DG_recomb = ptab->phi_DG[i];
      pdg->Geff_recomb_over_G = ptab->Geff_over_G[i];
      break;
    }
  }

  if (pdg->verbose >= 2) {
    printf("DG bg tabulated: %d points, z_max=%.1e, z_eq=%.1f\n",
           n_z, z_max, z_eq);
    printf("  sigma at z=0:   %.6f\n", pdg->sigma_today);
    printf("  sigma at z_eq:  %.6f\n", pdg->sigma_eq);
    printf("  sigma at z*:    %.6f\n", pdg->sigma_recomb);
    printf("  G_eff/G at z*:  %.6f\n", pdg->Geff_recomb_over_G);
  }

  return _SUCCESS_;
}

int dg_background_free(struct dg_background_table * ptab) {
  if (ptab == NULL) return _SUCCESS_;
  if (ptab->z) free(ptab->z);
  if (ptab->a) free(ptab->a);
  if (ptab->H) free(ptab->H);
  if (ptab->cs) free(ptab->cs);
  if (ptab->Geff_over_G) free(ptab->Geff_over_G);
  if (ptab->sigma_DG) free(ptab->sigma_DG);
  if (ptab->phi_DG) free(ptab->phi_DG);
  if (ptab->V) free(ptab->V);
  if (ptab->rho_DG) free(ptab->rho_DG);
  if (ptab->w_DG) free(ptab->w_DG);
  return _SUCCESS_;
}

/* ============================================================================
 * SOUND HORIZON COMPUTATION
 *
 * r_s(z*) = integral from z* to infinity of c_s(z) / H(z) dz
 *
 * In DG, H_eff(z) = H(z) * sqrt(G_eff(z)/G) near recombination, so:
 *   r_s^DG = integral c_s / [H * sqrt(G_eff/G)] dz
 *
 * Wait: this is incorrect physics. The xi*R*phi^2 term modifies G in the
 * Friedmann equation, so H itself is shifted. The correct form is:
 *   H^2(z) in DG = H_LCDM^2(z) * G_eff/G  near recombination
 *
 * So r_s shrinks by sqrt(1+xi)^{-1/2} in the simple analytical limit.
 *
 * The integration here uses the tabulated G_eff(z) profile.
 * ============================================================================ */

/* Trapezoidal integration with logarithmic z weighting */
static double trapezoidal_integral(
                                   double * z, double * f,
                                   int n, int i_lo, int i_hi
                                   ) {
  double sum = 0.0;
  int i;
  for (i = i_lo; i < i_hi; i++) {
    double dz = z[i+1] - z[i];
    /* In our table, z is decreasing (i=0 at z_max). Use abs. */
    sum += 0.5 * (f[i] + f[i+1]) * fabs(dz);
  }
  return sum;
}

int dg_compute_sound_horizon(
                             dg_struct * pdg,
                             struct dg_background_table * ptab,
                             double z_star,
                             double * rs_LCDM,
                             double * rs_DG
                             ) {
  int i;
  int n = ptab->n_z;

  /* Find index closest to z_star (note: z is decreasing with i) */
  int i_star = -1;
  for (i = 0; i < n; i++) {
    if (ptab->z[i] <= z_star) {
      i_star = i;
      break;
    }
  }
  if (i_star < 1 || i_star >= n) {
    fprintf(stderr, "z* not in tabulated range\n");
    return _FAILURE_;
  }

  /* Build integrands cs/H (LCDM) and cs/(H*sqrt(G_eff/G)) (DG) */
  double * integ_LCDM = (double*)malloc(n * sizeof(double));
  double * integ_DG   = (double*)malloc(n * sizeof(double));
  if (!integ_LCDM || !integ_DG) return _FAILURE_;

  for (i = 0; i < n; i++) {
    double cs = ptab->cs[i];
    double H = ptab->H[i];
    double Geff_ratio = ptab->Geff_over_G[i];
    integ_LCDM[i] = cs / H;
    integ_DG[i]   = cs / (H * sqrt(Geff_ratio));
  }

  /* Integrate from i=0 (z_max) to i_star */
  *rs_LCDM = trapezoidal_integral(ptab->z, integ_LCDM, n, 0, i_star);
  *rs_DG   = trapezoidal_integral(ptab->z, integ_DG,   n, 0, i_star);

  /* Update DG struct with the actual r_s shift */
  pdg->rs_shift = (*rs_DG - *rs_LCDM) / (*rs_LCDM);

  if (pdg->verbose >= 1) {
    printf("DG sound horizon at z*=%.0f:\n", z_star);
    printf("  r_s LCDM = %.4f Mpc\n", *rs_LCDM);
    printf("  r_s DG   = %.4f Mpc\n", *rs_DG);
    printf("  Delta_rs/rs = %.4f%% (Boltzmann integral)\n",
           pdg->rs_shift * 100.0);
    printf("  vs analytical: %.4f%% [(1+xi)^{-1/2} - 1]\n",
           dg_rs_shift_analytical(pdg) * 100.0);
  }

  free(integ_LCDM);
  free(integ_DG);
  return _SUCCESS_;
}

/* ============================================================================
 * GROWTH FACTOR
 *
 * Mészáros equation modified by G_eff(k,a):
 *   d^2 D / d (ln a)^2 + (2 + (d ln H/d ln a)) * dD/d ln a
 *      - (3/2) * Omega_m(a) * G_eff(k,a)/G * D = 0
 *
 * Simple ODE solver: 4th order Runge-Kutta in ln(a).
 * ============================================================================ */

static int find_z_index(struct dg_background_table * ptab, double z) {
  /* z is decreasing in i */
  int i;
  for (i = 0; i < ptab->n_z - 1; i++) {
    if (ptab->z[i] >= z && ptab->z[i+1] < z) return i;
  }
  return ptab->n_z - 1;
}

static double interp_value(struct dg_background_table * ptab,
                           double z, double * arr) {
  int i = find_z_index(ptab, z);
  if (i < 0 || i >= ptab->n_z - 1) return arr[i < 0 ? 0 : ptab->n_z - 1];
  double z0 = ptab->z[i], z1 = ptab->z[i+1];
  double frac = (z - z0) / (z1 - z0);
  return arr[i] + frac * (arr[i+1] - arr[i]);
}

int dg_compute_growth(
                      dg_struct * pdg,
                      struct dg_background_table * ptab,
                      double k,
                      double * a_array,
                      int n_a,
                      double * D_array,
                      double * f_array
                      ) {
  /* Solve from a_init = 1e-3 to a=1 in log(a) steps */
  int i;
  int n_steps = 5000;
  double lna_min = log(1.0e-3);
  double lna_max = log(1.0);
  double dlna = (lna_max - lna_min) / (double)(n_steps - 1);

  double * D_table = (double*)malloc(n_steps * sizeof(double));
  double * f_table = (double*)malloc(n_steps * sizeof(double));
  double * lna     = (double*)malloc(n_steps * sizeof(double));
  if (!D_table || !f_table || !lna) {
    free(D_table); free(f_table); free(lna);
    return _FAILURE_;
  }

  /* Initial conditions: in matter era, D ~ a, f = 1 */
  D_table[0] = exp(lna_min);
  f_table[0] = 1.0;
  lna[0] = lna_min;

  /* Get Omega_m today from ratio rho_m/rho_total at z=0 */
  /* Use approximate: 0.3153 (Planck) */
  double Omega_m0 = 0.3153;
  double Omega_L0 = 0.6847;

  for (i = 0; i < n_steps - 1; i++) {
    double cur_lna = lna_min + i * dlna;
    double cur_a = exp(cur_lna);
    double cur_z = 1.0/cur_a - 1.0;

    /* Get H, G_eff/G at this z */
    double H_z = interp_value(ptab, cur_z, ptab->H);
    double Geff_ratio = interp_value(ptab, cur_z, ptab->Geff_over_G);
    /* Add scale dependence: */
    double Geff_k = Geff_ratio * dg_Geff_k_over_G(pdg, k, cur_a);

    /* Omega_m(a) = Omega_m0 * a^{-3} / E^2(a) */
    double E2 = Omega_m0 * pow(cur_a, -3.0) + Omega_L0;
    double Omega_m_a = Omega_m0 * pow(cur_a, -3.0) / E2;

    /* d ln H / d ln a (logarithmic friction in Mészáros eq.) */
    double dlnH_dlna;
    {
      double a2 = cur_a * 1.001;
      double z2 = 1.0/a2 - 1.0;
      double H2 = interp_value(ptab, z2, ptab->H);
      dlnH_dlna = log(H2/H_z) / log(a2/cur_a);
    }

    /* RK4 step for [D, dD/d ln a] */
    double D = D_table[i];
    double dD = f_table[i] * D;  /* dD/d ln a = f * D */

    /* Equation: d^2D/d(lna)^2 = -[2 + dlnH/dlna] * dD/d(lna)
     *           + (3/2) * Omega_m_a * Geff_k * D */
    double d2D_step = -(2.0 + dlnH_dlna) * dD + 1.5 * Omega_m_a * Geff_k * D;

    /* Simple Euler (sufficient for our purposes; can be upgraded to RK4) */
    D_table[i+1] = D + dD * dlna;
    double dD_new = dD + d2D_step * dlna;
    if (D_table[i+1] > 0) {
      f_table[i+1] = dD_new / D_table[i+1];
    } else {
      f_table[i+1] = 1.0;
    }
    lna[i+1] = cur_lna + dlna;
  }

  /* Interpolate to user-provided a_array */
  for (i = 0; i < n_a; i++) {
    double cur_lna = log(a_array[i]);
    /* Find j such that lna[j] <= cur_lna <= lna[j+1] */
    int j = (int)((cur_lna - lna_min) / dlna);
    if (j < 0) j = 0;
    if (j >= n_steps - 1) j = n_steps - 2;
    double frac = (cur_lna - lna[j]) / (lna[j+1] - lna[j]);
    D_array[i] = D_table[j] + frac * (D_table[j+1] - D_table[j]);
    f_array[i] = f_table[j] + frac * (f_table[j+1] - f_table[j]);
  }

  free(D_table); free(f_table); free(lna);
  return _SUCCESS_;
}

/* ============================================================================
 * SIGMA_8 PREDICTION
 *
 * Uses the LCDM transfer function and modulates by S(k) = P_DG/P_LCDM.
 * The sigma_8^DG calculation requires integrating over the top-hat window:
 *   sigma_8^2 = (1/2pi^2) * int dk k^2 P(k) W^2(k*R_8)
 *
 * For practical purposes we use the analytical approximation:
 *   sigma_8^DG = sigma_8^LCDM * sqrt(<S(k)>_W8)
 * where the average over the top-hat is dominated by k_eff ≈ 0.20 h/Mpc.
 * ============================================================================ */

double dg_compute_sigma8(
                         dg_struct * pdg,
                         double Omega_m,
                         double Omega_b,
                         double h_hubble,
                         double sigma8_LCDM_input
                         ) {
  /* Suppress warning */
  (void)Omega_m; (void)Omega_b; (void)h_hubble;

  /* For now use the simple top-hat approximation */
  return sigma8_LCDM_input * sqrt(dg_S_of_k(pdg, pdg->k_eff));
}

/* ============================================================================
 * REPORT
 * ============================================================================ */

void dg_print_cosmology_report(
                               dg_struct * pdg,
                               struct dg_background_table * ptab
                               ) {
  printf("\n");
  printf("================================================================\n");
  printf(" DG Cosmology Report (mini Boltzmann)\n");
  printf("================================================================\n");

  /* Sound horizon */
  double rs_L, rs_D;
  if (dg_compute_sound_horizon(pdg, ptab, 1090.0, &rs_L, &rs_D) == _SUCCESS_) {
    printf("\n SOUND HORIZON\n");
    printf("  r_s LCDM       = %.4f Mpc\n", rs_L);
    printf("  r_s DG         = %.4f Mpc  (-%.2f%%)\n",
           rs_D, -100.0*(rs_D-rs_L)/rs_L);
    /* Required Delta H_0/H_0 to keep theta_s constant: */
    double dH = -100.0*(rs_D-rs_L)/rs_L;
    printf("  H0 shift req.  = +%.3f%%  -> H_0 = %.2f km/s/Mpc\n",
           dH, 67.36 * (1.0 + dH/100.0));
  }

  /* sigma_8 */
  double s8 = dg_compute_sigma8(pdg, 0.3153, 0.0493, 0.6736, 0.811);
  printf("\n SIGMA_8\n");
  printf("  sigma_8 DG     = %.4f  (LCDM: 0.811, KiDS: 0.766±0.020)\n", s8);

  printf("================================================================\n\n");
}
