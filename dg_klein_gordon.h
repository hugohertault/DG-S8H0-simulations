/**
 * @file dg_klein_gordon.h
 * @brief Real Klein-Gordon evolution for the Dark Boson phi_DG.
 *
 * Solves the equation of motion for the canonically normalized field
 * phi_DG = sqrt(6)*M_Pl*sigma on the Rosen-Morse potential with
 * non-minimal coupling xi*R*phi^2:
 *
 *   ddot{phi} + 3*H*dot{phi} + dV/dphi + xi*R*phi = 0
 *
 * In conformal time tau (CLASS convention):
 *   phi'' + 2*aH*phi' + a^2 * (dV/dphi + xi*R*phi) = 0
 *
 * where R = 6*(a''/a^3) in conformal-time FRW.
 *
 * The solution gives phi_DG(z) which is then used to compute
 * the actual (not smoothstep) G_eff(z)/G profile:
 *
 *   G_eff(z)/G = 1 / (1 - 8*pi*xi*phi_DG^2/M_Pl^2)
 *
 * Copyright (c) 2026 Hugo Hertault, Tahiti.
 */

#ifndef DG_KLEIN_GORDON_H
#define DG_KLEIN_GORDON_H

#include "dark_geometry.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Klein-Gordon trajectory: phi(z), phi_prime(z), G_eff(z)/G */
struct dg_kg_trajectory {
  int n;                  /**< Number of redshift points */
  double * z;             /**< Redshift grid */
  double * a;             /**< Scale factor */
  double * H;             /**< H(z) [1/Mpc] */
  double * phi;           /**< Canonical field phi_DG */
  double * phi_dot;       /**< d phi / d cosmic time */
  double * V;             /**< Potential V(phi) */
  double * dV;            /**< dV/dphi */
  double * R_ricci;       /**< Ricci scalar R(z) */
  double * Geff_over_G;   /**< G_eff(z)/G (real, not smoothstep) */
  double * w_DG;          /**< Equation of state of phi_DG */
};

/**
 * Solve Klein-Gordon for phi_DG(z) given a tabulated background H(z).
 *
 * Initial conditions (deep in radiation era, z >> z_eq):
 *   phi  = phi_init   (small, attractor)
 *   phi' = 0          (slow-roll start)
 *
 * The field rolls down V(sigma) as the universe expands and reaches
 * sigma → 0 (i.e. I → 1) at z=0.
 *
 * Integration uses 4th-order Runge-Kutta in ln(a).
 *
 * @param pdg       DG struct
 * @param ptraj     Output trajectory (caller must allocate / free)
 * @param H_table   Pre-tabulated H(z) [1/Mpc]
 * @param z_table   z grid
 * @param n_table   number of points
 * @param Omega_m   matter density today
 * @param Omega_L   Lambda today
 * @param Omega_r   radiation today
 * @return _SUCCESS_ or _FAILURE_
 */
int dg_kg_solve(
                dg_struct * pdg,
                struct dg_kg_trajectory * ptraj,
                double * H_table,
                double * z_table,
                int n_table,
                double Omega_m,
                double Omega_L,
                double Omega_r
                );

/**
 * Allocate KG trajectory arrays.
 */
int dg_kg_alloc(struct dg_kg_trajectory * ptraj, int n);

/**
 * Free KG trajectory arrays.
 */
int dg_kg_free(struct dg_kg_trajectory * ptraj);

/**
 * Compute G_eff(z)/G from the actual phi_DG(z) profile.
 *
 * G_eff/G = 1 / (1 - 8*pi*xi*phi^2/M_Pl^2)
 *
 * In CLASS units (M_Pl = 1), this becomes:
 *   G_eff/G = 1 / (1 - 8*pi*xi*phi^2)
 *
 * For very small phi (linear regime):
 *   G_eff/G ≈ 1 + 8*pi*xi*phi^2
 *
 * @param pdg DG struct
 * @param phi Canonical field value
 * @return G_eff/G ≥ 1
 */
double dg_kg_Geff_over_G_from_phi(const dg_struct * pdg, double phi);

#ifdef __cplusplus
}
#endif

#endif /* DG_KLEIN_GORDON_H */
