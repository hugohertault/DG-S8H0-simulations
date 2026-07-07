/**
 * Patch for: source/input.c
 *
 * Adds DG (Dark Geometry) parameter parsing.
 *
 * Apply: insert these blocks in input_read_parameters() after the
 *        existing parameter readers (look for "use_ppf" or similar).
 *
 * After adding, also patch the precompiler to include dark_geometry.h.
 */

/* ============================================================================
 * STEP 1: Add to top of input.c (after #include "input.h"):
 * ============================================================================ */

#include "dark_geometry.h"

/* ============================================================================
 * STEP 2: In input_read_parameters(), add DG parameter parsing.
 *
 * Insert after the block reading scalar field parameters (search for
 * "scf_parameters" — typically near line 4000-4500 of input.c).
 *
 * The full block to add:
 * ============================================================================ */

  /* ---- Dark Geometry parameters ---- */
  {
    int flag_dg;
    char string1[_LINE_LENGTH_MAX_];

    /* Default: DG off, has_scf will not be triggered by DG */
    pba->dg.use_dg = _FALSE_;
    pba->dg.verbose = 0;

    /* Read use_dg flag */
    class_call(parser_read_string(pfc, "use_dg", &string1, &flag_dg, errmsg),
               errmsg, errmsg);

    if ((flag_dg == _TRUE_) &&
        ((strstr(string1, "y") != NULL) || (strstr(string1, "Y") != NULL) ||
         (strstr(string1, "1") != NULL))) {

      /* Initialize DG */
      class_call(dg_init(&(pba->dg), 1), pba->dg.error_message, errmsg);

      /* Activate scalar field for DG. The scf_potential is set to "DG"
       * which routes V_scf/dV_scf/ddV_scf to dg_V_scf etc. */
      pba->has_scf = _TRUE_;
      pba->scf_potential = scf_potential_DG;  /* new enum value, see step 3 */

      /* Set initial conditions:
       * In DG, sigma starts at large negative value (deep in fibre, I << 1)
       * at very early times, and rolls toward sigma=0 (I=1) today.
       * In canonical field: phi_DG = sqrt(6) * M_Pl * sigma.
       * We use M_Pl=1 (CLASS internal units). */
      pba->phi_ini_scf       = sqrt(6.0) * (-2.0);  /* rough early-time value */
      pba->phi_prime_ini_scf = 0.0;                  /* slow-roll initial */
      pba->attractor_ic_scf  = _FALSE_;              /* explicit IC */

      /* Attach DG struct to scf_parameters for V_scf access */
      pba->scf_parameters = (double*)&(pba->dg);
      /* Note: scf_parameters is normally an array of doubles. We hijack it
       * to point to our struct. This is a CLASS-internal hack. A cleaner
       * approach is to add pba->dg_handle directly. */
    }
  }

/* ============================================================================
 * STEP 3: Add to common.h (or scf parameters enum location):
 * ============================================================================ */

/* Existing enum (from common.h or input.h):
 * enum scf_potential_options {
 *   scf_potential_axion,
 *   scf_potential_pNGB,
 *   ...
 * };
 *
 * Add: */
#define scf_potential_DG  100  /* high value to avoid collision */
