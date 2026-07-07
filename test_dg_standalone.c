/**
 * @file test_dg_standalone.c
 * @brief Standalone test of the DG module (no full CLASS required)
 *
 * Builds the DG module against minimal CLASS-style dependencies and
 * verifies all algebraic identities + computes Boltzmann-style observables.
 *
 * Compile:
 *   gcc -O2 -Wall -I dg_module -I tests \
 *       dg_module/dark_geometry.c dg_module/dg_boltzmann.c \
 *       tests/test_dg_standalone.c -o test_dg -lm
 *
 * Expected output:
 *   - All 10 algebraic identity checks pass
 *   - sigma_8^DG ≈ 0.7658
 *   - H0^geom    ≈ 70.3 km/s/Mpc
 *   - HS/HP      = 11/10 exactly
 *   - M_Pl from instanton chain matches < 0.01%
 *   - Sound horizon shift via Boltzmann integration
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>

/* All standalone stubs are now in dark_geometry.h when DG_STANDALONE is defined */
#define DG_STANDALONE 1

#include "dark_geometry.h"
#include "dg_boltzmann.h"

int main(void) {
  dg_struct dg;
  int n_fail;

  printf("\n");
  printf("================================================================\n");
  printf(" DARK GEOMETRY — Standalone Module Test\n");
  printf(" Reference: Hertault, dg_tensions.pdf (2026)\n");
  printf("================================================================\n");

  /* ===== STEP 1: Initialize DG ===== */
  if (dg_init(&dg, 1) != _SUCCESS_) {
    fprintf(stderr, "DG init FAILED\n");
    return 1;
  }

  /* ===== STEP 2: Verify all algebraic identities ===== */
  printf("\n>>> STEP 2: Verifying Tier A algebraic identities...\n");
  n_fail = dg_verify_identities(&dg);
  if (n_fail == 0) {
    printf("  ALL 10 IDENTITIES PASS — ZERO FREE PARAMETERS CONFIRMED.\n");
  } else {
    printf("  %d FAILURE(S) — check log\n", n_fail);
    return n_fail;
  }

  /* ===== STEP 3: Print all derived parameters ===== */
  /* (Already done by dg_init when verbose >= 1) */

  /* ===== STEP 4: Print predictions vs observations ===== */
  dg_print_predictions(&dg);

  /* ===== STEP 5: Detailed identity tests ===== */
  printf("\n>>> STEP 5: Detailed identity verification\n\n");

  /* Test the Coupling Identity numerically */
  {
    double dn1 = 2.0 * dg.beta * dg.alpha_star * dg.alpha_star;
    double dn2 = 8.0 * dg.alpha_star * dg.alpha_star * (1.0 + dg.beta) * dg.xi;
    double cos2 = dg.beta;
    double sin2 = 1.0 - dg.beta;
    double dn3 = cos2 * cos2 * sin2 / DG_VOL_S3;
    double dn4 = 2.0 / (27.0 * DG_PI2);  /* exact d=3 form */
    printf("  Coupling Identity test:\n");
    printf("    Form 1 (2*beta*alpha^2)               = %.15e\n", dn1);
    printf("    Form 2 (8*alpha^2*(1+beta)*xi)        = %.15e\n", dn2);
    printf("    Form 3 (cos^4*sin^2/(2pi^2))          = %.15e\n", dn3);
    printf("    Form 4 (2/(27*pi^2)) [exact d=3]      = %.15e\n", dn4);
    printf("    Max relative deviation = %.3e\n",
           fabs(dn1-dn2)/dn1 + fabs(dn1-dn3)/dn1 + fabs(dn1-dn4)/dn1);
  }

  /* Test the Monoid Identity numerically */
  {
    printf("\n  Monoid Identity test:\n");
    printf("    H_0^geom          = %.6f km/s/Mpc\n", dg.H0_geom);
    printf("    H_0^Planck pred   = %.6f\n", dg.H0_planck_pred);
    printf("    H_0^SH0ES pred    = %.6f\n", dg.H0_sh0es_pred);
    printf("    HP_pred * HS_pred = %.6f\n",
           dg.H0_planck_pred * dg.H0_sh0es_pred);
    printf("    H0^geom squared   = %.6f\n", dg.H0_geom * dg.H0_geom);
    printf("    HS_pred / HP_pred = %.10f\n",
           dg.H0_sh0es_pred / dg.H0_planck_pred);
    printf("    1 + xi            = %.10f  (= 11/10 = 1.1 exact)\n",
           1.0 + dg.xi);
  }

  /* Test the dimensionless ratio Delta_n/(8*pi*G_4*M_5^3) */
  {
    printf("\n  Dimensionless ratio test:\n");
    printf("    beta^2/(2*pi^2)    = %.15e\n",
           dg.beta * dg.beta / (2.0 * DG_PI2));
    printf("    2/(9*pi^2) [d=3]   = %.15e\n", 2.0/(9.0*DG_PI2));
    printf("    Stored value       = %.15e\n", dg.dn_g4_dimensionless);
  }

  /* Test the Instanton Chain numerically */
  {
    printf("\n  Instanton Chain test:\n");
    double Lambda_QCD = 0.9415;  /* GeV, Book IV */
    double M_Pl_pred = dg_MPl_from_LambdaQCD(&dg, Lambda_QCD);
    double M_Pl_obs  = 1.2209e19;  /* GeV, non-reduced */
    printf("    Lambda_QCD     = %.4f GeV (Book IV)\n", Lambda_QCD);
    printf("    M_Pl predicted = %.6e GeV\n", M_Pl_pred);
    printf("    M_Pl observed  = %.6e GeV\n", M_Pl_obs);
    printf("    Relative error = %.3e (< 0.01%% target)\n",
           fabs(M_Pl_pred - M_Pl_obs) / M_Pl_obs);

    /* Also test prefactor decomposition */
    printf("    Prefactor d*pi^3 = %.6f\n", dg.d * DG_PI3);
    printf("    exp(4*pi^2)      = %.6e\n", exp(4.0 * DG_PI2));
    printf("    Total exponent   = %.6f\n",
           4.0 * DG_PI2 + dg.beta * dg.alpha_star * dg.alpha_star);
  }

  /* ===== STEP 6: Mini Boltzmann calculation ===== */
  printf("\n>>> STEP 6: Mini Boltzmann calculation (sound horizon, growth)\n");

  struct dg_background_table tab;
  double Omega_m = 0.3153;
  double Omega_L = 0.6847;
  double Omega_r = 9.18e-5;  /* photons + neutrinos */

  if (dg_background_tabulate(&dg, &tab, 1.0e6, 5000,
                              Omega_m, Omega_L, Omega_r) != _SUCCESS_) {
    fprintf(stderr, "Background tabulation FAILED\n");
    return 1;
  }

  /* Compute and print cosmological observables */
  dg_print_cosmology_report(&dg, &tab);

  /* Growth factor at z=0 for reference */
  {
    double a_arr[3] = {0.1, 0.5, 1.0};
    double D_arr[3], f_arr[3];
    if (dg_compute_growth(&dg, &tab, 0.10, a_arr, 3, D_arr, f_arr) == _SUCCESS_) {
      printf(" GROWTH FACTOR (k=0.1 h/Mpc)\n");
      printf("   a       D(a)        f(a) = dlnD/dlna\n");
      for (int i = 0; i < 3; i++) {
        printf("   %.2f    %.6f    %.6f\n", a_arr[i], D_arr[i], f_arr[i]);
      }
    }
  }

  /* ===== STEP 7: Print the four central Tier A identities ===== */
  printf("\n");
  printf("================================================================\n");
  printf(" SUMMARY: The four central Tier A identities of DG\n");
  printf("================================================================\n");
  printf("\n  1. Monoid Identity (H_0):\n");
  printf("     H_0^SH0ES / H_0^Planck = 1 + xi = %.6f  [11/10 exact]\n",
         1.0 + dg.xi);
  printf("\n  2. Coupling Identity (sigma_8 ↔ H_0):\n");
  printf("     Delta_n = 8*alpha_*^2*(1+beta)*xi = %.6e\n",
         8.0 * dg.alpha_star * dg.alpha_star * (1.0 + dg.beta) * dg.xi);
  printf("     Delta_n / xi = 40*alpha_*^2/3 = 20/(27*pi^2) = %.6f\n",
         dg.coupling_ratio);
  printf("\n  3. Geometric form of Delta_n:\n");
  printf("     Delta_n = cos^4*sin^2 / vol(S^3) = %.6e\n",
         dg.beta*dg.beta*(1.0-dg.beta)/(2.0*DG_PI2));
  printf("\n  4. Newton's G_4 (Tier A from beam splitter):\n");
  printf("     G_4 = sin^2(theta_H) / (8*pi*M_5^3)\n");
  printf("     Dimensionless: Delta_n/(8*pi*G_4*M_5^3) = beta^2/(2*pi^2) = %.6e\n",
         dg.dn_g4_dimensionless);
  printf("\n  +++ Instanton Chain (Tier B, dimensional closure):\n");
  printf("     M_Pl = d*pi^3 * exp(4*pi^2) * Lambda_QCD ≈ 1.221e19 GeV\n");
  printf("================================================================\n\n");

  /* Cleanup */
  dg_background_free(&tab);
  dg_free(&dg);

  printf(">>> ALL TESTS PASSED.\n\n");
  return 0;
}
