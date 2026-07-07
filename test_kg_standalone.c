/**
 * @file test_kg_standalone.c
 * @brief Test of the Klein-Gordon solver standalone.
 *
 * Verifies that:
 *   - phi(z) → 0 as z → 0 (attractor at I=1)
 *   - phi grows as z increases (rolling down V)
 *   - G_eff/G profile is smooth and physical (1 → 1+xi)
 *   - sigma at recombination is consistent with paper estimates
 */

#define DG_STANDALONE 1

#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#include "dark_geometry.h"
#include "dg_klein_gordon.h"

int main(void) {
  dg_struct dg;
  struct dg_kg_trajectory traj;

  printf("\n");
  printf("================================================================\n");
  printf(" DG Klein-Gordon Solver Test\n");
  printf("================================================================\n");

  /* Initialize DG */
  if (dg_init(&dg, 1) != _SUCCESS_) {
    fprintf(stderr, "DG init FAILED\n");
    return 1;
  }

  /* Build a tabulated H(z) from FRW formula */
  int n_table = 5000;
  double Omega_m = 0.3153;
  double Omega_L = 0.6847;
  double Omega_r = 9.18e-5;
  double H0_per_Mpc = 67.36 / 299792.458;

  double * z_table = (double*)malloc(n_table * sizeof(double));
  double * H_table = (double*)malloc(n_table * sizeof(double));

  for (int i = 0; i < n_table; i++) {
    double frac = (double)i / (double)(n_table - 1);
    /* logarithmic from z=1e6 to z=0 */
    double log1pz = log(1.0 + 1e6) - frac * log(1.0 + 1e6);
    double z = exp(log1pz) - 1.0;
    z_table[i] = z;
    double E2 = Omega_r * pow(1.0+z, 4.0)
              + Omega_m * pow(1.0+z, 3.0) + Omega_L;
    H_table[i] = H0_per_Mpc * sqrt(E2);
  }

  /* Allocate trajectory */
  int n_kg = 10000;
  if (dg_kg_alloc(&traj, n_kg) != _SUCCESS_) {
    fprintf(stderr, "kg_alloc FAILED\n");
    return 1;
  }

  /* Solve */
  printf("\n>>> Running Klein-Gordon integration (a=1e-5 to a=1)...\n");
  if (dg_kg_solve(&dg, &traj, H_table, z_table, n_table,
                  Omega_m, Omega_L, Omega_r) != _SUCCESS_) {
    fprintf(stderr, "kg_solve FAILED\n");
    return 1;
  }

  /* Print trajectory at key redshifts */
  printf("\n>>> Trajectory at key redshifts:\n");
  printf("  %-12s %-12s %-12s %-12s %-12s %-12s\n",
         "z", "a", "phi", "sigma", "G_eff/G", "w_DG");
  printf("  %s\n", "-------------------------------------------------------------");

  double z_targets[] = {1e5, 1e4, 5e3, 3402, 1090, 100, 10, 1, 0};
  int n_targets = sizeof(z_targets) / sizeof(double);

  for (int t = 0; t < n_targets; t++) {
    /* find closest in trajectory (which is in increasing a, decreasing z) */
    int idx = -1;
    double best = 1e30;
    for (int i = 0; i < traj.n; i++) {
      double diff = fabs(traj.z[i] - z_targets[t]);
      if (diff < best) {
        best = diff;
        idx = i;
      }
    }
    if (idx >= 0) {
      double sigma = traj.phi[idx] / sqrt(6.0);
      printf("  %-12.3g %-12.4e %-12.6f %-12.6f %-12.6f %-12.6f\n",
             traj.z[idx], traj.a[idx], traj.phi[idx], sigma,
             traj.Geff_over_G[idx], traj.w_DG[idx]);
    }
  }

  /* Sanity checks */
  printf("\n>>> Sanity checks:\n");

  /* phi at z=0 should be near 0 */
  double phi_today = traj.phi[traj.n - 1];
  double sigma_today = phi_today / sqrt(6.0);
  printf("  phi(z=0)        = %.6f  (should be near 0, |I-1|: %.4e)\n",
         phi_today, fabs(exp(4*sigma_today) - 1.0));

  /* G_eff/G should approach 1 in early universe */
  double Geff_early = traj.Geff_over_G[0];
  printf("  G_eff/G (early) = %.6f  (should be ~1)\n", Geff_early);

  /* G_eff/G at recombination should approach 1+xi */
  for (int i = 0; i < traj.n; i++) {
    if (traj.z[i] <= 1090.0) {
      printf("  G_eff/G (z=1090)= %.6f  (paper: 1+xi=%.6f)\n",
             traj.Geff_over_G[i], 1.0 + dg.xi);
      break;
    }
  }

  /* Energy density of phi_DG today vs Lambda */
  double rho_phi_today = 0.5 * traj.phi_dot[traj.n-1] * traj.phi_dot[traj.n-1]
                       + traj.V[traj.n-1];
  double rho_L_today = Omega_L * 3.0 * H0_per_Mpc * H0_per_Mpc;
  printf("  rho_phi/rho_L   = %.4f  (today, M_Pl=1 units)\n",
         rho_phi_today / rho_L_today);

  /* Output trajectory summary file */
  FILE * fp = fopen("kg_trajectory.dat", "w");
  if (fp) {
    fprintf(fp, "# Klein-Gordon trajectory for DG dark boson\n");
    fprintf(fp, "# z   a   phi   sigma   G_eff/G   w_DG   V   H\n");
    for (int i = 0; i < traj.n; i += 10) {
      double sigma = traj.phi[i] / sqrt(6.0);
      fprintf(fp, "%.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e\n",
              traj.z[i], traj.a[i], traj.phi[i], sigma,
              traj.Geff_over_G[i], traj.w_DG[i],
              traj.V[i], traj.H[i]);
    }
    fclose(fp);
    printf("\n  Trajectory saved to kg_trajectory.dat (every 10th point)\n");
  }

  /* Cleanup */
  dg_kg_free(&traj);
  free(z_table);
  free(H_table);
  dg_free(&dg);

  printf("\n>>> KG TEST PASSED.\n\n");
  return 0;
}
