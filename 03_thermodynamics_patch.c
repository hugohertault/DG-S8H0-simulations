/**
 * Patch for: source/thermodynamics.c
 *
 * Modifies the sound horizon computation to include the DG G_eff(z)
 * profile when use_dg is enabled.
 *
 * The standard CLASS sound horizon is computed in thermodynamics_helium_recombination()
 * (or thermodynamics_at_z() for r_s as a function of z). The relevant formula:
 *
 *   r_s(z) = integral from z to infinity of c_s(z')/H(z') dz'
 *
 * In DG, near recombination H is enhanced by sqrt(G_eff/G), which shrinks r_s.
 * Equivalently we can replace c_s/H by c_s/[H*sqrt(G_eff/G)] in the integrand.
 */

/* ============================================================================
 * STEP 1: Add to top of thermodynamics.c after existing includes:
 * ============================================================================ */

#include "dark_geometry.h"

/* ============================================================================
 * STEP 2: Find the sound horizon computation. In CLASS the sound horizon is
 * computed inside the thermodynamics_workspace where the integration variable
 * is conformal time. The relevant snippet (look for "rs"):
 *
 * Original code (from thermodynamics.c):
 *   pvecback[pba->index_bg_rs] += (cs_squared * dtau / sqrt(3.0));
 *
 * Modified version: divide by sqrt(G_eff/G) when DG is active.
 * ============================================================================ */

/* In thermodynamics_solve_with_recfast() or wherever rs is integrated: */

  if (pba->dg.use_dg == _TRUE_) {
    /* Get DG modulation at this z */
    double z_local = pvecback[pba->index_bg_a];
    z_local = 1.0/z_local - 1.0;
    double Geff_ratio;
    if (z_local > 3.0 * pba->z_eq) {
      Geff_ratio = 1.0;
    } else if (z_local < pba->z_eq) {
      Geff_ratio = 1.0 + pba->dg.xi;
    } else {
      double s = (3.0 * pba->z_eq - z_local) / (2.0 * pba->z_eq);
      double smoothstep = s * s * (3.0 - 2.0 * s);
      Geff_ratio = 1.0 + pba->dg.xi * smoothstep;
    }
    /* The DG-modified r_s integrand is c_s/(H*sqrt(G_eff/G)) */
    pvecback[pba->index_bg_rs] += sqrt(cs_squared) * dtau / sqrt(Geff_ratio);
    /* Note: this is conceptually equivalent to using H_eff = H*sqrt(G_eff/G).
     *
     * Strictly, the correct procedure is to modify H in the Friedmann equation
     * during background_functions(). But that requires extensive changes to
     * background.c that interact with all other modules. The approximation
     * here captures the dominant effect on r_s. */
  } else {
    /* Standard LCDM r_s integration */
    pvecback[pba->index_bg_rs] += sqrt(cs_squared) * dtau / sqrt(3.0);
  }

/* ============================================================================
 * Alternative cleaner approach: modify H in background_functions() instead.
 *
 * If you prefer to do it correctly at the background level, in background.c
 * function background_functions(), after H^2 is computed:
 * ============================================================================ */

/* In background_functions(), after the standard H^2 is computed: */

  if (pba->dg.use_dg == _TRUE_) {
    /* Compute G_eff/G modulation */
    double Geff_ratio;
    double z = 1.0/a - 1.0;
    if (z > 3.0 * pba->z_eq) {
      Geff_ratio = 1.0;
    } else if (z < pba->z_eq) {
      Geff_ratio = 1.0 + pba->dg.xi;
    } else {
      double s = (3.0 * pba->z_eq - z) / (2.0 * pba->z_eq);
      double smoothstep = s * s * (3.0 - 2.0 * s);
      Geff_ratio = 1.0 + pba->dg.xi * smoothstep;
    }
    /* Enhance H^2 by G_eff/G during the relevant epoch.
     * This implements dH^2 = (G_eff - G) * 8*pi/3 * rho_total. */
    pvecback[pba->index_bg_H] *= sqrt(Geff_ratio);
    pvecback[pba->index_bg_H_prime] *= sqrt(Geff_ratio);
  }

/* ============================================================================
 * STEP 3: Choose ONE of the two approaches above. The first (modifying r_s
 * integrand) is less invasive but only affects r_s. The second (modifying H
 * itself) is more correct but propagates through all other observables.
 *
 * For physical accuracy: use approach 2 (modify H).
 * For minimal patch: use approach 1 (modify r_s integrand only).
 * ============================================================================ */
