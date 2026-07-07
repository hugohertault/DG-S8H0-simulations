/**
 * Patch for: source/background.c
 *
 * Integrates DG by routing V_scf/dV_scf/ddV_scf to the DG potential
 * functions when use_dg is enabled.
 *
 * Apply: modify the existing V_scf/dV_scf/ddV_scf functions at the
 *        bottom of background.c to dispatch to DG when appropriate.
 */

/* ============================================================================
 * STEP 1: Add at top of background.c after #include "background.h":
 * ============================================================================ */

#include "dark_geometry.h"

/* ============================================================================
 * STEP 2: Replace V_scf, dV_scf, ddV_scf at the bottom of background.c.
 *
 * Original (paraphrased):
 *   double V_scf(struct background *pba, double phi) {
 *     return V_e_scf(pba, phi) * V_p_scf(pba, phi);
 *   }
 *
 * Modified version that dispatches based on scf_potential:
 * ============================================================================ */

double V_scf(struct background *pba, double phi) {
  /* If DG is enabled, route to DG potential */
  if (pba->dg.use_dg == _TRUE_) {
    double sigma = phi / sqrt(6.0);
    return dg_V_potential(&(pba->dg), sigma);
  }
  /* Default CLASS behaviour */
  return V_e_scf(pba, phi) * V_p_scf(pba, phi);
}

double dV_scf(struct background *pba, double phi) {
  if (pba->dg.use_dg == _TRUE_) {
    double sigma = phi / sqrt(6.0);
    return dg_dV_potential(&(pba->dg), sigma) / sqrt(6.0);
  }
  return dV_e_scf(pba, phi) * V_p_scf(pba, phi)
       + V_e_scf(pba, phi) * dV_p_scf(pba, phi);
}

double ddV_scf(struct background *pba, double phi) {
  if (pba->dg.use_dg == _TRUE_) {
    double sigma = phi / sqrt(6.0);
    return dg_ddV_potential(&(pba->dg), sigma) / 6.0;
  }
  return ddV_e_scf(pba, phi) * V_p_scf(pba, phi)
       + 2.0*dV_e_scf(pba, phi) * dV_p_scf(pba, phi)
       + V_e_scf(pba, phi) * ddV_p_scf(pba, phi);
}

/* ============================================================================
 * STEP 3: Add DG to background struct.
 *
 * In include/background.h, inside `struct background`, add:
 * ============================================================================ */

  /* ----- Dark Geometry sub-module ----- */
  dg_struct dg;

/* ============================================================================
 * STEP 4: After background_solve() completes, fill DG-derived quantities.
 *
 * Add at the end of background_solve(), just before return _SUCCESS_:
 * ============================================================================ */

  /* If DG is enabled, fill DG observables from the integrated background */
  if (pba->dg.use_dg == _TRUE_) {

    /* Get sigma at recombination by interpolation:
     * z_star ~ 1090 (could be passed in from thermodynamics) */
    double z_star = 1090.0;
    double tau_at_z;
    int last_index;
    double pvecback_local[200];  /* large enough for any background vector */

    class_call(background_tau_of_z(pba, z_star, &tau_at_z),
               pba->error_message, pba->error_message);

    class_call(background_at_tau(pba, tau_at_z, long_info, normal,
                                 &last_index, pvecback_local),
               pba->error_message, pba->error_message);

    if (pba->index_bg_phi_scf > 0) {
      double phi_recomb = pvecback_local[pba->index_bg_phi_scf];
      double sigma_recomb = phi_recomb / sqrt(6.0);
      pba->dg.sigma_recomb     = sigma_recomb;
      pba->dg.phi_DG_recomb    = phi_recomb;
      pba->dg.Geff_recomb_over_G = 1.0 + pba->dg.xi;  /* simple analytical */
    }

    if (pba->dg.verbose >= 1) {
      printf(" -> DG: sigma at z*=1090: %.6f\n", pba->dg.sigma_recomb);
    }
  }
