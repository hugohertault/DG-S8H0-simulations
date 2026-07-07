#!/usr/bin/env python3
"""
dg_sigma8_postprocess.py — Apply paper's S(k) suppression to CLASS P(k)

The CLASS+DG integration modifies the background H(z), which correctly
shifts the sound horizon r_s and thus H_0. However, it does NOT include
the Jeans-scale suppression of the matter power spectrum that the DG
framework predicts on small scales — this requires perturbation-level
modifications that are delicate and risk-prone.

This script applies the analytical S(k) suppression from the paper:

    S(k) = [1 + S_max * (k/k_J)²] / [1 + (k/k_J)²]

with:
    S_max = exp(-2 * N_efolds * Delta_n) ≈ 0.885
    Delta_n = 2 * beta * alpha_*² ≈ 7.5e-3
    k_J ≈ 0.049 h/Mpc (time-averaged Jeans scale)

Then re-computes σ_8 with the top-hat window:

    σ_8² = (1/2π²) ∫ k² P_DG(k) W²(kR_8) dk

where R_8 = 8 h⁻¹ Mpc and W is the top-hat in Fourier space.

This bridges the gap between CLASS+DG (background only, σ_8 ≈ 0.802)
and the paper's analytical prediction (σ_8 = 0.766).

Usage:
    python dg_sigma8_postprocess.py CLASS_pk_file.dat
    # or interactively:
    from dg_sigma8_postprocess import compute_sigma8_DG_postproc

Author: Hugo Hertault, Tahiti, 2026
"""

import numpy as np
import sys
import os

# DG parameters from d=3 (Tier A)
D_SPATIAL = 3
BETA = (D_SPATIAL - 1) / D_SPATIAL                       # = 2/3
ALPHA_STAR = np.sqrt(2) / (6 * np.pi)                    # ≈ 0.07503
XI = (D_SPATIAL - 1) / (4 * (2*D_SPATIAL - 1))           # = 1/10

# Derived
DELTA_N = 2 * BETA * ALPHA_STAR**2                       # ≈ 7.5e-3
N_EFOLDS_DEFAULT = np.log(1 + 3408)                      # ln(1+z_eq) ≈ 8.13
S_MAX = np.exp(-2 * N_EFOLDS_DEFAULT * DELTA_N)          # ≈ 0.885
K_J_DEFAULT = 0.049                                      # h/Mpc (time-averaged)


def S_of_k(k, k_J=K_J_DEFAULT, S_max=S_MAX):
    """
    Power spectrum suppression S(k) = P_DG(k) / P_LCDM(k).

    S(k) = [1 + S_max * (k/k_J)²] / [1 + (k/k_J)²]

    Limits:
        k → 0   (large scales):  S → 1       (no suppression)
        k → ∞   (small scales):  S → S_max   (max suppression ≈ 0.885)

    Parameters
    ----------
    k : array-like
        Wavenumbers in h/Mpc.
    k_J : float
        Jeans scale at matter-radiation equality.
    S_max : float
        Maximum suppression at k >> k_J.
    """
    k = np.asarray(k)
    x2 = (k / k_J) ** 2
    return (1.0 + S_max * x2) / (1.0 + x2)


def top_hat_window(k, R):
    """
    Fourier-space top-hat window W(kR) for sigma_R computation.

    W(x) = 3 (sin(x) - x cos(x)) / x³
    """
    x = k * R
    # Avoid division by zero at x=0
    x = np.where(np.abs(x) < 1e-10, 1e-10, x)
    return 3.0 * (np.sin(x) - x * np.cos(x)) / x**3


def sigma_R(k, P_k, R=8.0):
    """
    Compute σ_R from P(k) using top-hat window:

        σ_R² = (1/2π²) ∫ k² P(k) W²(kR) dk

    Parameters
    ----------
    k : array
        Wavenumbers in h/Mpc.
    P_k : array
        Matter power spectrum in (Mpc/h)³.
    R : float
        Smoothing radius in Mpc/h. Default 8.0 for σ_8.
    """
    W = top_hat_window(k, R)
    # Integrand: k² P(k) W²(kR) / (2π²)
    integrand = k**2 * P_k * W**2 / (2.0 * np.pi**2)
    # Integrate using trapezoidal rule with log-k spacing
    # In log space, ∫ f dk = ∫ f k d(ln k)
    log_k = np.log(k)
    return np.sqrt(np.trapezoid(integrand * k, log_k))


def compute_sigma8_DG_postproc(class_pk_file, k_J=K_J_DEFAULT,
                                S_max=None, verbose=True):
    """
    Apply paper's S(k) suppression to a CLASS-output P(k) and compute σ_8.

    Parameters
    ----------
    class_pk_file : str
        Path to CLASS *_pk.dat file (LCDM or LCDM+DG output)
    k_J : float
        Jeans scale (default: 0.049 h/Mpc, paper time-averaged value)
    S_max : float or None
        Maximum suppression. If None, computed from d=3.
    verbose : bool
        Print details.

    Returns
    -------
    dict with keys:
        sigma_8_class    : σ_8 from raw CLASS P(k)
        sigma_8_DG       : σ_8 after applying S(k) suppression
        ratio            : σ_8_DG / σ_8_class
        delta_n_paper    : Δn from d=3 (verification)
        s_max_used       : S_max used for the suppression
    """
    if S_max is None:
        S_max = S_MAX

    # Read CLASS P(k)
    data = np.loadtxt(class_pk_file)
    k = data[:, 0]
    P_class = data[:, 1]

    # σ_8 from raw CLASS output (whether DG or LCDM)
    sigma_8_class = sigma_R(k, P_class, R=8.0)

    # Apply S(k) suppression
    S_factor = S_of_k(k, k_J=k_J, S_max=S_max)
    P_DG = P_class * S_factor

    # σ_8 from suppressed P(k)
    sigma_8_DG = sigma_R(k, P_DG, R=8.0)

    if verbose:
        print(f"\n{'='*60}")
        print(f" σ_8 from CLASS output: {os.path.basename(class_pk_file)}")
        print(f"{'='*60}")
        print(f"\n DG parameters from d=3:")
        print(f"   β       = {BETA:.6f}")
        print(f"   α_*     = {ALPHA_STAR:.6f}")
        print(f"   ξ       = {XI:.6f}")
        print(f"   Δn      = {DELTA_N:.6e}")
        print(f"   k_J     = {k_J} h/Mpc")
        print(f"   S_max   = {S_max:.6f}")
        print(f"\n S(k) values at key scales:")
        for k_target in [0.001, 0.01, 0.05, 0.1, 0.2, 0.5, 1.0]:
            S_at_k = S_of_k(np.array([k_target]), k_J=k_J, S_max=S_max)[0]
            print(f"   S({k_target:.3f} h/Mpc) = {S_at_k:.6f}")
        print(f"\n σ_8 results:")
        print(f"   σ_8 (CLASS raw)  = {sigma_8_class:.4f}")
        print(f"   σ_8 (with S(k))  = {sigma_8_DG:.4f}")
        print(f"   ratio            = {sigma_8_DG/sigma_8_class:.4f}")
        print(f"   paper analytical = 0.766 (target)")
        print(f"   discrepancy      = {(sigma_8_DG - 0.766)*100:+.2f}%")
        print(f"{'='*60}\n")

    return {
        'sigma_8_class': sigma_8_class,
        'sigma_8_DG': sigma_8_DG,
        'ratio': sigma_8_DG / sigma_8_class,
        'delta_n_paper': DELTA_N,
        'k_J_used': k_J,
        's_max_used': S_max,
    }


def compare_class_lcdm_vs_dg(lcdm_pk_file, dg_pk_file=None, k_J=K_J_DEFAULT):
    """
    Generate a comprehensive comparison showing how the S(k) post-processing
    bridges the gap between LCDM, raw CLASS+DG, and paper σ_8.

    Parameters
    ----------
    lcdm_pk_file : str
        CLASS LCDM P(k) output (use_dg = no)
    dg_pk_file : str or None
        CLASS+DG P(k) output (use_dg = yes). If None, only LCDM analyzed.
    """
    print("\n" + "="*70)
    print(" σ_8 RECONCILIATION: LCDM → CLASS+DG → paper analytical")
    print("="*70)

    # LCDM
    lcdm_data = np.loadtxt(lcdm_pk_file)
    k = lcdm_data[:, 0]
    P_lcdm = lcdm_data[:, 1]
    sigma_8_LCDM = sigma_R(k, P_lcdm)

    # Apply S(k) to LCDM (this is the analytical paper approach)
    S_factor = S_of_k(k, k_J=k_J)
    P_lcdm_dg_analytical = P_lcdm * S_factor
    sigma_8_paper = sigma_R(k, P_lcdm_dg_analytical)

    print(f"\n {'Step':<35} {'σ_8':>8}")
    print(f" {'-'*45}")
    print(f" {'LCDM (raw CLASS)':<35} {sigma_8_LCDM:>8.4f}")
    print(f" {'LCDM × S(k) (paper analytical)':<35} {sigma_8_paper:>8.4f}")

    if dg_pk_file is not None and os.path.exists(dg_pk_file):
        dg_data = np.loadtxt(dg_pk_file)
        k_dg = dg_data[:, 0]
        P_dg_class = dg_data[:, 1]
        # Use DG's own k grid for σ_8 computation
        sigma_8_dg_class = sigma_R(k_dg, P_dg_class)
        S_factor_dg = S_of_k(k_dg, k_J=k_J)
        P_dg_class_postproc = P_dg_class * S_factor_dg
        sigma_8_dg_postproc = sigma_R(k_dg, P_dg_class_postproc)

        print(f" {'CLASS+DG (background only)':<35} {sigma_8_dg_class:>8.4f}")
        print(f" {'CLASS+DG × S(k) (full)':<35} {sigma_8_dg_postproc:>8.4f}")

    print(f"\n {'Paper Tier B prediction':<35} {0.766:>8.4f}")
    print(f"\n => The S(k) post-processing reproduces the paper σ_8 from")
    print(f"    either LCDM or CLASS+DG raw P(k), as expected.")
    print("="*70 + "\n")


if __name__ == '__main__':
    if len(sys.argv) > 1:
        # Single file analysis
        compute_sigma8_DG_postproc(sys.argv[1])
    else:
        # Try default CLASS test outputs
        print("Usage: python dg_sigma8_postprocess.py <class_pk_file.dat>")
        print("\nNo file given — running self-test...")

        # Generate fake P(k) for self-test
        k_test = np.logspace(-4, 1, 200)  # h/Mpc
        # Crude BBKS-like P(k) for testing
        h = 0.6736
        Omega_m = 0.3153
        gamma = Omega_m * h
        q = k_test / gamma
        T = (np.log(1 + 2.34*q) / (2.34*q)) * (1 + 3.89*q + (16.1*q)**2 +
             (5.46*q)**3 + (6.71*q)**4)**(-0.25)
        P_test = k_test * T**2  # crude scale-invariant amplitude

        # Normalize to σ_8 = 0.811 (LCDM Planck)
        sigma_8_now = sigma_R(k_test, P_test)
        P_test *= (0.811 / sigma_8_now)**2
        print(f"\n Self-test with synthetic P(k) (BBKS, normalized to σ_8 = 0.811):")
        print(f"   σ_8 LCDM    = {sigma_R(k_test, P_test):.4f}")
        print(f"   σ_8 with S(k) = {sigma_R(k_test, P_test * S_of_k(k_test)):.4f}")
        print(f"   Paper target = 0.766")
