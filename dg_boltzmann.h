/**
 * @file dg_boltzmann.h
 * @brief Mini Boltzmann-style routines for DG: r_s and growth factor.
 *
 * This is NOT a full Boltzmann solver. It implements the minimal subset
 * needed to validate the DG predictions:
 *
 *   1. Background expansion H(z) with DG corrections (xi*R*phi^2 near z*)
 *   2. Sound horizon r_s(z*) by direct integration with G_eff(z)
 *   3. Linear growth factor D(a) and growth exponent f(a)
 *   4. sigma_8 prediction from S(k) modulation
 *
 * All quantities can be cross-checked against analytical DG identities.
 *
 * Copyright (c) 2026 Hugo Hertault, Tahiti.
 */

#ifndef DG_BOLTZMANN_H
#define DG_BOLTZMANN_H

#include "dark_geometry.h"

/* Tabulated background structure for DG */
struct dg_background_table {
  int n_z;             /**< Number of redshift points */
  double * z;          /**< Redshift array */
  double * a;          /**< Scale factor array */
  double * H;          /**< H(z) [Mpc^-1] */
  double * cs;         /**< Sound speed [c units] */
  double * Geff_over_G;/**< G_eff(z)/G modulation from xi*R*phi^2 */
  double * sigma_DG;   /**< Conformal mode sigma(z) */
  double * phi_DG;     /**< Canonical DG field */
  double * V;          /**< Rosen-Morse potential at sigma(z) */
  double * rho_DG;     /**< DG energy density */
  double * w_DG;       /**< DG equation of state */
};

/**
 * Allocate and tabulate DG background quantities from z=0 to z=z_max.
 *
 * Solves the Klein-Gordon equation for sigma in matter+radiation+Lambda
 * background, computes G_eff(z) modulation, and tabulates everything.
 *
 * @param pdg     DG struct
 * @param ptab    Output: filled background table (caller must free)
 * @param z_max   Maximum redshift (typically 1e6 to cover BBN)
 * @param n_z    Number of redshift points
 * @param Omega_m Matter density today
 * @param Omega_L Dark energy / cosmological constant today
 * @param Omega_r Radiation density today (sets z_eq)
 * @return _SUCCESS_ or _FAILURE_
 */
int dg_background_tabulate(
                           dg_struct * pdg,
                           struct dg_background_table * ptab,
                           double z_max,
                           int n_z,
                           double Omega_m,
                           double Omega_L,
                           double Omega_r
                           );

/**
 * Free a tabulated background.
 */
int dg_background_free(struct dg_background_table * ptab);

/**
 * Compute the sound horizon at recombination by direct integration.
 *
 *   r_s(z*) = integral from z* to infinity of c_s(z) / H(z) dz
 *
 * Done in two ways:
 *   - LCDM (G_eff = G everywhere)
 *   - DG   (G_eff(z) from the table)
 *
 * The fractional shift is the proper Boltzmann answer for Method 2/3
 * of the paper.
 *
 * @param pdg   DG struct
 * @param ptab  Tabulated background
 * @param z_star Redshift of recombination (typically 1090)
 * @param rs_LCDM Output: r_s in LCDM [Mpc]
 * @param rs_DG   Output: r_s in DG   [Mpc]
 * @return _SUCCESS_ or _FAILURE_
 */
int dg_compute_sound_horizon(
                             dg_struct * pdg,
                             struct dg_background_table * ptab,
                             double z_star,
                             double * rs_LCDM,
                             double * rs_DG
                             );

/**
 * Compute the growth factor D(a) and growth exponent f(a) = d ln D / d ln a.
 *
 * Solves the modified Mészáros equation:
 *   D'' + (2 + (H'/H)) * D' / ln(a) - (3/2) * Omega_m(a) * G_eff(k,a)/G * D = 0
 *
 * @param pdg       DG struct
 * @param ptab      Tabulated background
 * @param k         Wavenumber [h/Mpc] (for k-dependent G_eff)
 * @param a_array   Scale factors at which to compute D, f
 * @param n_a       Number of scale factors
 * @param D_array   Output: D(a)
 * @param f_array   Output: f(a)
 * @return _SUCCESS_ or _FAILURE_
 */
int dg_compute_growth(
                      dg_struct * pdg,
                      struct dg_background_table * ptab,
                      double k,
                      double * a_array,
                      int n_a,
                      double * D_array,
                      double * f_array
                      );

/**
 * Compute sigma_8(z) using the LCDM transfer function P_LCDM(k)
 * modulated by S(k) = P_DG(k)/P_LCDM(k).
 *
 * Uses an analytical approximation for the transfer function (BBKS or EH98)
 * since the full computation requires CLASS.
 *
 * @param pdg       DG struct
 * @param Omega_m   Matter density today
 * @param Omega_b   Baryon density today
 * @param h_hubble  reduced Hubble h = H_0/100
 * @param sigma8_LCDM_input sigma_8 in LCDM (used as normalization anchor)
 * @return sigma_8^DG
 */
double dg_compute_sigma8(
                         dg_struct * pdg,
                         double Omega_m,
                         double Omega_b,
                         double h_hubble,
                         double sigma8_LCDM_input
                         );

/**
 * Print a DG cosmology report comparing LCDM vs DG predictions.
 *
 * @param pdg   DG struct
 * @param ptab  Tabulated background
 */
void dg_print_cosmology_report(
                               dg_struct * pdg,
                               struct dg_background_table * ptab
                               );

#endif
