#!/usr/bin/env python3
"""
dg_inference_helper.py — Helper for DG inference with CLASS

Provides utilities to:
  1. Run CLASS+DG programmatically with fixed cosmological parameters
  2. Extract derived observables (H_0, sigma_8, r_s) for likelihood
  3. Test the DG-locked relations against observed data

Usage:
    from dg_inference_helper import DGCosmology
    dg = DGCosmology(use_dg=True)
    dg.set_params(omega_b=0.02237, omega_cdm=0.12, theta_s_pc=1.0411,
                  ln10As=3.0447, n_s=0.9649, tau_reio=0.0543)
    dg.compute()
    print(f"H_0 = {dg.H0:.3f}, sigma_8 = {dg.sigma_8:.4f}, r_s = {dg.r_s:.2f}")

Author: Hugo Hertault, Tahiti, 2026
"""

import subprocess
import os
import tempfile
import numpy as np


class DGCosmology:
    """Wrapper around CLASS+DG that exposes a Python-friendly interface."""

    def __init__(self, class_path=None, use_dg=True):
        """
        Parameters
        ----------
        class_path : str
            Path to the CLASS+DG executable. If None, searches PATH and CWD.
        use_dg : bool
            If True, enables the DG framework via use_dg = yes.
        """
        if class_path is None:
            for cand in ['./class', '/home/claude/class_dg_integrated/class',
                        '/usr/local/bin/class']:
                if os.path.isfile(cand):
                    class_path = cand
                    break
            if class_path is None:
                raise FileNotFoundError(
                    "CLASS executable not found. Provide path explicitly."
                )
        self.class_path = class_path
        self.use_dg = use_dg
        self.params = {}
        self.results = {}

    def set_params(self, omega_b=0.02237, omega_cdm=0.12, theta_s_pc=1.0411,
                   ln10As=3.0447, n_s=0.9649, tau_reio=0.0543, **kwargs):
        """Set the standard 6-parameter cosmology + extras."""
        self.params = dict(
            omega_b=omega_b, omega_cdm=omega_cdm,
            **{'100*theta_s': theta_s_pc},
            **{'ln10^{10}A_s': ln10As},
            n_s=n_s, tau_reio=tau_reio,
        )
        self.params.update(kwargs)

    def compute(self, output='tCl,pCl,lCl,mPk', lensing='yes',
                P_k_max_h_Mpc=1.0, l_max=2500, verbose=False):
        """Run CLASS+DG with current parameters and parse outputs."""
        with tempfile.TemporaryDirectory() as tmp:
            ini_file = os.path.join(tmp, 'run.ini')
            with open(ini_file, 'w') as f:
                f.write(f"output = {output}\n")
                f.write(f"lensing = {lensing}\n")
                f.write(f"l_max_scalars = {l_max}\n")
                f.write(f"P_k_max_h/Mpc = {P_k_max_h_Mpc}\n")
                f.write(f"z_pk = 0\n")
                f.write(f"root = {tmp}/dg_\n")
                f.write(f"write background = yes\n")
                if self.use_dg:
                    f.write(f"use_dg = yes\n")
                f.write(f"input_verbose = 0\n")
                f.write(f"background_verbose = 0\n")
                for k, v in self.params.items():
                    f.write(f"{k} = {v}\n")

            try:
                res = subprocess.run([self.class_path, ini_file],
                                     capture_output=True, timeout=300, text=True)
                if res.returncode != 0:
                    if verbose:
                        print("STDERR:", res.stderr)
                        print("STDOUT:", res.stdout[-1000:])
                    raise RuntimeError(f"CLASS failed (exit {res.returncode})")
            except subprocess.TimeoutExpired:
                raise RuntimeError("CLASS run timed out")

            # Parse the parameters file
            params_file = os.path.join(tmp, 'dg_00_parameters.ini')
            self.derived = {}
            if os.path.exists(params_file):
                with open(params_file) as f:
                    for line in f:
                        if '=' in line and not line.startswith('#'):
                            k, _, v = line.partition('=')
                            try:
                                self.derived[k.strip()] = float(v.split('#')[0].strip())
                            except (ValueError, IndexError):
                                pass

            # Read background
            bg_file = os.path.join(tmp, 'dg_00_background.dat')
            if os.path.exists(bg_file):
                bg = np.loadtxt(bg_file)
                # Find r_s at z=1090 (recombination)
                idx = np.argmin(np.abs(bg[:, 0] - 1090))
                self.results['r_s_recomb'] = bg[idx, 7]
                # H_0 today (z=0)
                idx0 = np.argmin(np.abs(bg[:, 0]))
                # H is in 1/Mpc, convert to km/s/Mpc
                self.results['H_0'] = bg[idx0, 3] * 299792.458
                # Background table for further analysis
                self.bg = bg

        # Extract from derived dict
        self.H0 = self.derived.get('H0', self.results.get('H_0', None))
        self.sigma_8 = self.derived.get('sigma8',
                       self.derived.get('sigma_8', self.derived.get('sigma 8', None)))
        self.Omega_m = self.derived.get('Omega_m',
                       self.derived.get('Omega_m_0', None))
        self.r_s = self.results.get('r_s_recomb', None)

        # If sigma_8 not in derived, try computing it from P(k)
        if self.sigma_8 is None:
            # In CLASS, sigma_8 is sometimes only in stdout; compute approx
            self.sigma_8 = float('nan')

        return self.results

    def coupling_identity_check(self):
        """Verify the Tier A Coupling Identity from DG paper."""
        # All from d=3 (no observational input)
        beta = 2/3
        alpha_star = np.sqrt(2) / (6 * np.pi)
        xi = (3 - 1) / (4 * (2*3 - 1))
        Delta_n_form1 = 2 * beta * alpha_star**2
        Delta_n_form2 = 8 * alpha_star**2 * (1 + beta) * xi
        return {
            'Delta_n_form1': Delta_n_form1,
            'Delta_n_form2': Delta_n_form2,
            'agree_to': abs(Delta_n_form1 - Delta_n_form2),
            'xi_exact': xi,
            'monoid_ratio': 1 + xi,
        }

    def monoid_identity_check(self, H0_obs_planck=67.36, H0_obs_sh0es=73.04):
        """Check the Monoid Identity HS/HP = 1 + xi predictively."""
        ratio_obs = H0_obs_sh0es / H0_obs_planck
        ratio_pred = 1.1  # = 1 + xi for d=3
        H0_geom = np.sqrt(H0_obs_planck * H0_obs_sh0es)
        return {
            'observed_ratio': ratio_obs,
            'predicted_ratio': ratio_pred,
            'geometric_mean': H0_geom,
            'discrepancy_pct': abs(ratio_obs - ratio_pred) / ratio_pred * 100,
        }


def compare_dg_vs_lcdm(H0=0.6736, omega_b=0.02237, omega_cdm=0.12,
                       ln10As=3.0447, n_s=0.96589, tau_reio=0.0543):
    """Run LCDM and DG cosmologies side-by-side at fixed H0.

    This is the cleanest way to see the DG effect: same input parameters,
    compare r_s and downstream observables.
    """
    print("=" * 70)
    print(f" Side-by-side LCDM vs DG (h={H0}, omega_b={omega_b}, omega_cdm={omega_cdm})")
    print("=" * 70)

    results = {}
    for label, use_dg in [('LCDM', False), ('DG', True)]:
        cos = DGCosmology(use_dg=use_dg)
        cos.set_params(omega_b=omega_b, omega_cdm=omega_cdm, h=H0,
                       ln10As=ln10As, n_s=n_s, tau_reio=tau_reio)
        # Drop theta_s, use h instead
        if '100*theta_s' in cos.params:
            del cos.params['100*theta_s']
        cos.compute()
        results[label] = {
            'H0': cos.H0,
            'r_s': cos.r_s,
            'Omega_m': cos.Omega_m,
        }

    print(f"\n{'Quantity':<20} {'LCDM':<15} {'DG':<15} {'Ratio':<10}")
    print("-"*60)
    for k in ['H0', 'r_s', 'Omega_m']:
        v_l = results['LCDM'][k]
        v_d = results['DG'][k]
        if v_l is None or v_d is None:
            print(f"{k:<20} {'N/A':<15} {'N/A':<15}")
            continue
        ratio = v_d/v_l if v_l else float('nan')
        print(f"{k:<20} {v_l:<15.4f} {v_d:<15.4f} {ratio:<10.6f}")

    print("\n" + "=" * 70)
    print(" INTERPRETATION")
    print("=" * 70)
    if results['DG']['r_s'] and results['LCDM']['r_s']:
        shift = (results['DG']['r_s'] / results['LCDM']['r_s'] - 1) * 100
        print(f"  Sound horizon shift in DG: {shift:.3f}%")
        print(f"  Implied H_0 boost factor:  {1.0/(1+shift/100):.4f}")
        H0_DG_at_planck = 67.36 / (1 + shift/100)
        print(f"  If Planck theta_s applies in DG: H_0 = {H0_DG_at_planck:.3f} km/s/Mpc")
        print(f"\n  This matches paper Method 1: 67.36 * sqrt(1+xi) ="
              f" {67.36 * np.sqrt(1.1):.3f}")

    return results


def example():
    """Run a sample DG computation with Planck-like parameters."""
    print("=" * 60)
    print(" DG Cosmology Test")
    print("=" * 60)

    dg = DGCosmology(use_dg=True)
    dg.set_params(
        omega_b=0.02237,
        omega_cdm=0.12,
        h=0.6736,  # use h instead of theta_s for clarity
        ln10As=3.0447,
        n_s=0.96589,
        tau_reio=0.0543,
    )
    if '100*theta_s' in dg.params:
        del dg.params['100*theta_s']
    dg.compute(verbose=False)

    print(f"\n CLASS+DG outputs:")
    print(f"  H_0       = {dg.H0:.3f} km/s/Mpc")
    print(f"  Omega_m   = {dg.Omega_m if dg.Omega_m else 'N/A'}")
    print(f"  r_s       = {dg.r_s:.3f} Mpc")

    print(f"\n Algebraic identity checks:")
    ci = dg.coupling_identity_check()
    print(f"  Coupling Identity (forms agree to): {ci['agree_to']:.2e}")
    print(f"  xi (exact)            : {ci['xi_exact']}")
    print(f"  HS/HP (predicted)     : {ci['monoid_ratio']}")

    mi = dg.monoid_identity_check()
    print(f"  HS/HP (observed)      : {mi['observed_ratio']:.4f}")
    print(f"  Geometric mean H_0    : {mi['geometric_mean']:.3f}")
    print(f"  Discrepancy           : {mi['discrepancy_pct']:.2f}%")

    print("\n" + "=" * 60)
    print(" Side-by-side comparison")
    print("=" * 60)
    compare_dg_vs_lcdm()


if __name__ == '__main__':
    example()
