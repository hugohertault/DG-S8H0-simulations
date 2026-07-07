/**
 * @file dark_geometry.h
 * @brief Dark Geometry module for CLASS — unified dark sector from d=3
 *
 * This module integrates the Dark Geometry (DG) framework into CLASS:
 *
 *   1. The Dark Boson phi_DG = sqrt(6) M_Pl sigma rolling on the
 *      Rosen-Morse potential V(I) = beta(1-I)^2 with I = e^{4*sigma}
 *      provides the dark sector (DE + DM unification).
 *
 *   2. The mandatory non-minimal coupling xi*R*phi_DG^2 modifies G_eff
 *      near recombination, reducing r_s by ~4% and shifting H0 upward.
 *
 *   3. The xi R phi^2 modified-gravity (G_eff) term provides
 *      a late-time boost.
 *
 * All parameters derive from d_spatial = 3 alone:
 *   beta       = (d-1)/d         = 2/3
 *   alpha_star = sqrt(2)/(6*pi)  = 0.075026
 *   xi         = (d-1)/[4(2d-1)] = 1/10
 *
 * Reference paper:
 *   Hertault, "Resolving the sigma_8 and H_0 Tensions from First
 *   Principles in Dark Geometry", 2026.
 *
 * Companion identities (Tier A, all in the paper):
 *   - Coupling Identity:    Delta_n = 8*alpha_star^2*(1+beta)*xi
 *   - Monoid Identity:      H0^SH0ES / H0^Planck = 1 + xi = 11/10
 *   - Geometric form:       Delta_n = cos^4(theta_H)*sin^2(theta_H)/vol(S^3)
 *   - Newton's G:           G_4     = sin^2(theta_H) / (8*pi*M_5^3)
 *   - Dimensionless ratio:  Delta_n / (8*pi*G_4*M_5^3) = beta^2/(2*pi^2)
 *   - Instanton chain:      M_Pl    = d*pi^3 * exp(4*pi^2) * Lambda_QCD
 *
 * Copyright (c) 2026 Hugo Hertault, Tahiti.
 * Licensed under MIT, compatible with CLASS license.
 */

#ifndef DARK_GEOMETRY_H
#define DARK_GEOMETRY_H

/* In standalone mode (DG_STANDALONE defined), provide minimal stubs.
 * In CLASS-integrated mode, do NOT include CLASS headers — to avoid
 * circular includes. We use forward declaration instead. */
#ifdef DG_STANDALONE
  #ifndef _SUCCESS_
    #define _SUCCESS_ 0
    #define _FAILURE_ 1
    #define _TRUE_  1
    #define _FALSE_ 0
  #endif
  #ifndef _CLASS_ERRORMSG_DEFINED_
    typedef char ErrorMsg[2048];
    #define _CLASS_ERRORMSG_DEFINED_
  #endif
  #ifndef _CLASS_BACKGROUND_STUB_
    struct background {
      void * scf_parameters;
      ErrorMsg error_message;
      short use_dg;
      void * dg_handle;
    };
    #define _CLASS_BACKGROUND_STUB_
  #endif
#else
  /* CLASS-integrated mode: forward declaration only */
  struct background;
  #ifndef _SUCCESS_
    #define _SUCCESS_ 0
  #endif
  #ifndef _FAILURE_
    #define _FAILURE_ 1
  #endif
  #ifndef _TRUE_
    #define _TRUE_  1
  #endif
  #ifndef _FALSE_
    #define _FALSE_ 0
  #endif
  #ifndef _CLASS_ERRORMSG_DEFINED_
    typedef char ErrorMsg[2048];
    #define _CLASS_ERRORMSG_DEFINED_
  #endif
#endif

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * MATHEMATICAL CONSTANTS (high precision)
 * ============================================================================ */

#define DG_PI       3.141592653589793238462643383279
#define DG_SQRT2    1.414213562373095048801688724210
#define DG_PI2      (DG_PI*DG_PI)
#define DG_PI3      (DG_PI*DG_PI*DG_PI)
#define DG_PI4      (DG_PI*DG_PI*DG_PI*DG_PI)
#define DG_4PI2     (4.0*DG_PI2)
#define DG_VOL_S3   (2.0*DG_PI2)              /* vol(S^3) = 2*pi^2 */
#define DG_VOL_S2   (4.0*DG_PI)               /* vol(S^2) = 4*pi   */
#define DG_EXP_4PI2 1.39341985008118e+17      /* exp(4*pi^2) */

/* ============================================================================
 * FUNDAMENTAL DG PARAMETERS (DERIVED FROM d=3 ALONE)
 * ============================================================================ */

#define DG_D        3                /* spatial dimension (the only input) */

/** Holographic exponent beta = (d-1)/d
 *  d=3: beta = 2/3 = cos^2(theta_H) */
#define DG_BETA     ((double)(DG_D - 1) / (double)DG_D)

/** Hertault angle theta_H = arccos(sqrt((d-1)/d))
 *  d=3: theta_H ≈ 35.264° */
#define DG_THETA_H  acos(sqrt(DG_BETA))

/** Holographic coupling alpha_* = sin(2*theta_H)/(4*pi) = sqrt(2)/(6*pi)
 *  d=3: alpha_* ≈ 0.075026 */
#define DG_ALPHA_STAR   (DG_SQRT2 / (6.0 * DG_PI))

/** Non-minimal coupling xi = (d-1)/[4(2d-1)] = beta/[4(1+beta)]
 *  d=3: xi = 1/10 (three independent derivations) */
#define DG_XI       ((double)(DG_D - 1) / (4.0 * (2.0*DG_D - 1.0)))

/** Growth suppression rate Delta_n = 2*beta*alpha_*^2
 *  d=3: Delta_n = 7.505e-3
 *  Equivalent forms (Coupling Identity):
 *    = 8*alpha_*^2*(1+beta)*xi
 *    = cos^4(theta_H)*sin^2(theta_H) / vol(S^3) */
#define DG_DELTA_N  (2.0 * DG_BETA * DG_ALPHA_STAR * DG_ALPHA_STAR)

/** Number of e-folds since matter-radiation equality (z_eq ≈ 3408)
 *  N_efolds = ln(1+z_eq) ≈ 8.134
 *  Note: technically a function of z_eq which is set by CLASS background. */
#define DG_N_EFOLDS_DEFAULT  8.134

/** Maximum power spectrum suppression S_max = exp(-2*N*Delta_n)
 *  d=3: S_max ≈ 0.885 */
#define DG_S_MAX    exp(-2.0 * DG_N_EFOLDS_DEFAULT * DG_DELTA_N)

/* ============================================================================
 * DARK GEOMETRY STRUCTURE
 *
 * This is the main DG state, attached to the background structure
 * via a void* pointer to avoid circular header dependencies.
 * ============================================================================ */

struct dark_geometry {

  /* ------ Flags ------ */
  short use_dg;            /**< 1 if Dark Geometry is enabled, 0 if not */
  short verbose;           /**< 0=silent, 1=normal, 2=detailed */

  /* ------ Fundamental parameters (derived from d=3) ------ */
  double d;                /**< spatial dimension = 3 */
  double beta;             /**< holographic exponent (d-1)/d = 2/3 */
  double theta_H;          /**< Hertault angle ≈ 35.264° */
  double alpha_star;       /**< holographic coupling sqrt(2)/(6*pi) */
  double xi;               /**< non-minimal coupling 1/10 */
  double Delta_n;          /**< growth suppression rate 7.505e-3 */
  double S_max;            /**< maximum power suppression ≈ 0.885 */

  /* ------ Cosmological parameters set at init ------ */
  double k_J_eq;           /**< Jeans scale at z_eq [h/Mpc] */
  double k_eff;            /**< effective k for sigma_8 [h/Mpc] */

  /* ------ Algebraic identities (computed at init, stored for verification) ------ */
  /* Tier A: exact identities */
  double H0_ratio_predicted;  /**< 1+xi = H0^SH0ES/H0^Planck = 11/10 */
  double coupling_ratio;      /**< Delta_n/xi = 8*alpha^2*(1+beta) */
  double dn_g4_dimensionless; /**< Delta_n/(8*pi*G_4*M_5^3) = beta^2/(2*pi^2) */
  double instanton_prefactor; /**< d*pi^3 = 3*pi^3 ≈ 93.03 */

  /* ------ Predicted observables ------ */
  double H0_geom;          /**< sqrt(pi/N)/t_Pl ≈ 70.3 km/s/Mpc */
  double H0_planck_pred;   /**< H0_geom/sqrt(1+xi) ≈ 67.0 */
  double H0_sh0es_pred;    /**< H0_geom*sqrt(1+xi) ≈ 73.7 */
  double sigma8_pred;      /**< sigma_8^DG = sigma_8^LCDM*sqrt(S(k_eff)) */

  /* ------ Dark Boson dynamics (set during background integration) ------ */
  double sigma_today;      /**< sigma at I=1 (should be ~0) */
  double sigma_eq;         /**< sigma at matter-radiation equality */
  double sigma_recomb;     /**< sigma at recombination (z* ≈ 1090) */
  double phi_DG_today;     /**< phi_DG = sqrt(6)*M_Pl*sigma at z=0 */
  double phi_DG_recomb;    /**< phi_DG at recombination */

  /* ------ Field amplitude integral for r_s shift ------ */
  /* <phi_dot^2/(M_Pl^2 H^2)> averaged from z_eq to z* */
  double phidot2_over_MPlH_avg;

  /* ------ G_eff modification (used by thermodynamics) ------ */
  double Geff_recomb_over_G;   /**< G_eff/G near recombination ≥ 1 */
  double rs_shift;             /**< Delta r_s / r_s ≈ -4% */

  /* ------ Output: late-time G_eff (modified-gravity) contribution ------ */
  double Delta_H0_late;        /**< boost from xi R phi^2 G_eff [km/s/Mpc]; EoS stays w=-1 */

  /* ------ Internal: link to CLASS background struct ------ */
  void * pba_ptr;          /**< pointer to background (avoid circular deps) */

  /* ------ Error handling (CLASS convention) ------ */
  ErrorMsg error_message;
};

typedef struct dark_geometry dg_struct;

/* ============================================================================
 * MAIN FUNCTIONS
 * ============================================================================ */

/**
 * Initialize all DG parameters from d=3.
 *
 * This is called from input_read_parameters() after reading the .ini file
 * to set up dg->use_dg from the user input "use_dg = yes/no".
 *
 * @param pdg     Pointer to dark_geometry struct to fill
 * @param verbose Verbosity level (0=silent, 1=normal, 2=detailed)
 * @return _SUCCESS_ or _FAILURE_
 */
int dg_init(
            dg_struct * pdg,
            short verbose
            );

/**
 * Free DG memory (currently nothing to free, but kept for symmetry).
 *
 * @param pdg Initialized dark_geometry struct
 * @return _SUCCESS_
 */
int dg_free(
            dg_struct * pdg
            );

/**
 * Verify all algebraic identities of the framework.
 *
 * Tests:
 *   - Rosen-Morse identity s(s-1) = beta
 *   - xi formulas: beta/[4(1+beta)] = (d-1)/[4(2d-1)] = 1/10
 *   - Coupling Identity: Delta_n = 8*alpha^2*(1+beta)*xi = 2*beta*alpha^2
 *   - Geometric form: Delta_n = cos^4(theta_H)*sin^2(theta_H)/(2*pi^2)
 *   - Dimensionless ratio: Delta_n*(1-beta) / [beta^2*(1-beta)/(2*pi^2)] = (8pi*M5^3*G4)
 *   - Monoid Identity: HS/HP = 1+xi (using DG predicted values)
 *   - Instanton chain prefactor: d*pi^3 = 3*pi^3
 *
 * @param pdg Initialized dark_geometry struct
 * @return Number of failures (0 = all pass)
 */
int dg_verify_identities(
                         dg_struct * pdg
                         );

/**
 * Print DG parameters with derivation chain.
 *
 * @param pdg Initialized dark_geometry struct
 */
void dg_print_params(
                     const dg_struct * pdg
                     );

/**
 * Print DG predictions and comparison with observations.
 *
 * @param pdg Initialized dark_geometry struct
 */
void dg_print_predictions(
                          const dg_struct * pdg
                          );

/* ============================================================================
 * ROSEN-MORSE POTENTIAL ON THE FIBRE
 *
 * The conformal mode sigma is constrained by e^{4*sigma} = I in (0,1].
 * In logit coordinates u = ln[I/(1-I)] the potential V(I) = beta*(1-I)^2
 * becomes the Rosen-Morse II form:
 *   V(u) = beta/2 - (beta/2)*tanh(u/2) - (beta/4)*sech^2(u/2)
 *
 * Canonically normalized: phi_DG = sqrt(6)*M_Pl*sigma.
 * Equivalently: V(phi) in terms of the canonical field.
 * ============================================================================ */

/**
 * Rosen-Morse potential V(sigma) in DG.
 *
 * From V(I) = beta*(1-I)^2 with I = e^{4*sigma}:
 *   V(sigma) = beta * (1 - e^{4*sigma})^2
 *
 * The minimum is at sigma = 0 (I = 1), where V = 0.
 * For sigma → -infinity (I → 0), V → beta.
 *
 * @param pdg   DG struct
 * @param sigma Conformal mode value (sigma in R, with I = e^{4*sigma} in (0,1])
 * @return V(sigma) in units of M_Pl^4 (dimensionless if M_Pl=1)
 */
double dg_V_potential(
                      const dg_struct * pdg,
                      double sigma
                      );

/**
 * First derivative dV/dsigma.
 *
 * dV/dsigma = -8*beta * e^{4*sigma} * (1 - e^{4*sigma})
 *
 * @param pdg   DG struct
 * @param sigma Conformal mode value
 * @return dV/dsigma
 */
double dg_dV_potential(
                       const dg_struct * pdg,
                       double sigma
                       );

/**
 * Second derivative d^2V/dsigma^2.
 *
 * d2V/dsigma2 = -32*beta * e^{4*sigma} * (1 - 2*e^{4*sigma})
 *
 * @param pdg   DG struct
 * @param sigma Conformal mode value
 * @return d^2V/dsigma^2
 */
double dg_ddV_potential(
                        const dg_struct * pdg,
                        double sigma
                        );

/* ============================================================================
 * SCF INTERFACE FOR CLASS
 *
 * These are the wrappers that CLASS calls via V_scf/dV_scf/ddV_scf
 * when DG is enabled. They convert from canonical field phi_DG = sqrt(6)*M_Pl*sigma
 * to sigma and call the DG potential functions.
 * ============================================================================ */

/**
 * V_scf wrapper: V(phi) for canonical field phi = sqrt(6)*M_Pl*sigma.
 *
 * @param pba Background struct (must have dg attached)
 * @param phi Canonical field value
 * @return V(phi)
 */
double dg_V_scf(
                struct background * pba,
                double phi
                );

double dg_dV_scf(
                 struct background * pba,
                 double phi
                 );

double dg_ddV_scf(
                  struct background * pba,
                  double phi
                  );

/* ============================================================================
 * GEFF / SOUND HORIZON / SIGMA_8 PREDICTIONS
 * ============================================================================ */

/**
 * Effective gravitational coupling G_eff(z, k)/G in the presence of xi*R*phi^2.
 *
 * Background-level (no k-dependence in this function):
 *   G_eff(z)/G = 1 + 16*pi*G*xi*phi^2(z)/c^4  (linear in phi^2)
 *
 * Used by thermodynamics module for r_s computation.
 *
 * @param pdg     DG struct
 * @param phi_DG  Canonical Dark Boson field value at redshift z
 * @return G_eff/G ≥ 1
 */
double dg_Geff_over_G(
                      const dg_struct * pdg,
                      double phi_DG
                      );

/**
 * Scale-dependent G_eff(k, z)/G for matter perturbations.
 *
 * G_eff(k)/G = 1 + 2*alpha_*^2 / [1 + (k/k_J)^2]
 *
 * @param pdg DG struct
 * @param k   Wavenumber [h/Mpc]
 * @param a   Scale factor
 * @return G_eff(k,a)/G
 */
double dg_Geff_k_over_G(
                        const dg_struct * pdg,
                        double k,
                        double a
                        );

/**
 * Power spectrum suppression S(k) = P_DG(k) / P_LCDM(k).
 *
 * S(k) = [1 + S_max*(k/k_J)^2] / [1 + (k/k_J)^2]
 *
 * @param pdg DG struct
 * @param k   Wavenumber [h/Mpc]
 * @return S(k) in [S_max, 1]
 */
double dg_S_of_k(
                 const dg_struct * pdg,
                 double k
                 );

/**
 * Sound horizon shift Delta_rs/rs from G_eff modification.
 *
 * Method 1: analytical scaling, r_s^DG = r_s^LCDM * (1+xi)^{-1/2}
 *
 * @param pdg DG struct
 * @return Delta_rs/rs (negative number, ≈ -0.047)
 */
double dg_rs_shift_analytical(
                              const dg_struct * pdg
                              );

/**
 * Sound horizon shift Delta_rs/rs from direct integration.
 *
 * Method 2/3: integrates phi_DG(z) and G_eff(z) from recombination to today.
 * Requires the background table to be filled.
 *
 * @param pdg DG struct (with phidot2_over_MPlH_avg precomputed)
 * @return Delta_rs/rs from G_eff integral
 */
double dg_rs_shift_integral(
                            const dg_struct * pdg
                            );

/* ============================================================================
 * INSTANTON CHAIN: M_Pl FROM Lambda_QCD
 * ============================================================================ */

/**
 * Predict M_Pl from the QCD scale via the instanton chain:
 *
 *   M_Pl = d*pi^3 * exp(4*pi^2 + beta*alpha_*^2) * Lambda_QCD
 *
 * For Lambda_QCD = 0.9415 GeV (from Book IV) and d=3:
 *   M_Pl ≈ 1.221e19 GeV  (vs observed 1.2209e19 GeV, < 0.01% error)
 *
 * @param pdg          DG struct
 * @param Lambda_QCD   QCD scale in GeV
 * @return M_Pl in GeV
 */
double dg_MPl_from_LambdaQCD(
                             const dg_struct * pdg,
                             double Lambda_QCD
                             );

/* ============================================================================
 * EQUATION OF STATE w(z) FOR DG DARK ENERGY
 * ============================================================================ */

/**
 * COSMOLOGICAL DE EoS: frozen at w=-1 (Planckian mass). This returns -1.
 *
 * |1+w| ~ rho_c/M_Pl^4 ~ 1e-120 (frozen continuum).
 *
 * (Local w(rho) -1->0 is a separate, bookkept object.)
 *
 * @param pdg     DG struct
 * @param a       Scale factor
 * @param Omega_m Matter density today
 * @param Omega_L Lambda density today
 * @return w(a) ≥ -1
 */
double dg_w_of_a(
                 const dg_struct * pdg,
                 double a,
                 double Omega_m,
                 double Omega_L
                 );

#ifdef __cplusplus
}
#endif

#endif /* DARK_GEOMETRY_H */
