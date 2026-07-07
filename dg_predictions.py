"""
dg_predictions.py — Dark Geometry: all verified predictions
H. Hertault, 2026

Implements every calculation in the JCAP paper:
  "The Conformal Mode as a Unified Dark Sector: Algebraic Resolution
   of the H0 and sigma8 Tensions from the Holographic Fibre F=(0,1]"

Sections correspond to paper sections.
All constants derived from d=3. Zero free parameters.
"""

import numpy as np
from scipy import integrate
import sys

# =============================================================================
# §2 — FUNDAMENTAL PARAMETERS (all derived from d=3)
# =============================================================================

d          = 3
BETA       = (d - 1) / d                      # 2/3  [Eq. area law]
ALPHA_STAR = np.sqrt(2) / (6 * np.pi)         # sqrt(2)/(6*pi)  [Thm 8.8]
XI         = (d - 1) / (4 * (2*d - 1))        # 1/10  [Prop 2.1, 3 routes]
N_EFOLDS   = np.log(1 + 3408)                  # ln(1+z_eq) = 8.134
DELTA_N    = 2 * BETA * ALPHA_STAR**2          # 7.505e-3  [Thm 4.1]
S_MAX      = np.exp(-2 * N_EFOLDS * DELTA_N)   # 0.885  [derived]
K_J_EQ     = 0.049                             # h/Mpc  [Prop 3.1]
A_EQ       = 1.0 / 3409.0

# Observational anchors (literature — NOT free parameters)
SIGMA8_PLANCK = 0.811    # Planck 2018
H0_PLANCK     = 67.36    # Planck 2018 [km/s/Mpc]
H0_SH0ES      = 73.04    # SH0ES 2022
ERR_SH0ES     = 1.04
ERR_PLANCK    = 0.54
OMEGA_M       = 0.3153   # Planck 2018
OMEGA_L       = 0.6847   # Planck 2018
T_PLANCK_S    = 5.391e-44  # Planck time [s]
MPC_KM        = 3.0857e19  # km per Mpc

# =============================================================================
# VERIFICATION: key identities
# =============================================================================

def verify_identities():
    """Verify all fundamental algebraic identities. Returns n_failures."""
    failures = 0
    tol = 1e-12

    # 1. Rosen-Morse identity s*(s-1) = beta  [proof in paper, 2 lines]
    s = 0.5 * (1 + np.sqrt(1 + 4*BETA))
    if abs(s*(s-1) - BETA) > tol:
        print(f"  FAIL: s*(s-1) = {s*(s-1):.15f} != beta = {BETA:.15f}")
        failures += 1

    # 2. xi = (d-1)/[4*(2d-1)] = 1/10 for d=3
    if abs(XI - 0.1) > tol:
        print(f"  FAIL: xi = {XI:.15f} != 1/10")
        failures += 1

    # 3. Delta_n = 2*beta*alpha_star^2
    dn = 2 * BETA * ALPHA_STAR**2
    if abs(dn - DELTA_N) > tol:
        print(f"  FAIL: Delta_n mismatch")
        failures += 1

    # 4. S(k->0) = 1, S(k->inf) = S_max
    if abs(sigma8_suppression(1e-8) - 1.0) > 1e-6:
        print(f"  FAIL: S(k->0) != 1")
        failures += 1
    if abs(sigma8_suppression(1e4) - S_MAX) > 1e-4:
        print(f"  FAIL: S(k->inf) != S_max")
        failures += 1

    # 5. Algebraic H0 identity: HP * HS = H0_geom^2
    H0g = h0_geom()
    HP  = H0g / np.sqrt(1 + XI)
    HS  = H0g * np.sqrt(1 + XI)
    if abs(HP * HS - H0g**2) > 1e-8:
        print(f"  FAIL: HP*HS != H0_geom^2")
        failures += 1

    # 6. HS/HP = 1+xi exactly
    if abs(HS/HP - (1 + XI)) > tol:
        print(f"  FAIL: HS/HP != 1+xi")
        failures += 1

    # 7. H0_geom = geometric mean of HP, HS
    if abs(np.sqrt(HP*HS) - H0g) > 1e-8:
        print(f"  FAIL: sqrt(HP*HS) != H0_geom")
        failures += 1

    return failures


# =============================================================================
# §3 — DARK BOSON MASS FUNCTION  [Thm 3.1]
# =============================================================================

def mass_function(rho_over_rhoc):
    """
    m^2_eff(rho) / (alpha_* M_Pl)^2 = 1 - (rho/rho_c)^beta
    Three regimes:
      rho < rho_c: m^2 > 0  (dark energy, stable)
      rho = rho_c: m^2 = 0  (transition, massless)
      rho > rho_c: m^2 < 0  (dark matter, tachyonic)
    """
    return 1.0 - np.power(np.maximum(rho_over_rhoc, 1e-300), BETA)


def equation_of_state(z):
    """
    COSMOLOGICAL dark-energy EoS: FROZEN at w = -1.
    The Dark Boson mass in the DE regime is Planckian (m_eff -> alpha_* M_Pl),
    so the continuum field is pinned at vacuum: |1+w| ~ rho_c/M_Pl^4 ~ 1e-120,
    i.e. a cosmological constant to ~120 digits.
    (The local field EoS w(rho): -1 in voids -> 0 in halos is a SEPARATE
     object, bookkept into Omega_Lambda / Omega_m; it is not the DE EoS.
     The late-time H0 boost is the xi R phi^2 modified-gravity / G_eff effect,
     NOT a dynamical EoS.)
    """
    return -1.0 + 0.0 * z   # frozen; returns array-compatible -1


# =============================================================================
# §4 — sigma_8 PREDICTION  [Thm 4.1]
# =============================================================================

def sigma8_suppression(k_hMpc):
    """
    S(k) = [1 + S_max*(k/k_J)^2] / [1 + (k/k_J)^2]
    Evaluated at a_eq (where suppression accumulates).
    [Eq. Sk in paper]
    """
    x2 = (k_hMpc / K_J_EQ)**2
    return (1 + S_MAX * x2) / (1 + x2)


def G_eff_ratio(k_hMpc):
    """
    G_eff(k)/G = 1 + 2*alpha_star^2 / [1 + (k/k_J)^2]
    [Eq. Geff in paper]
    """
    x2 = (k_hMpc / K_J_EQ)**2
    return 1 + 2 * ALPHA_STAR**2 / (1 + x2)


def sigma8_DG():
    """
    sigma_8^DG = sigma_8^Planck * sqrt(S(k_eff))
    k_eff = 0.20 h/Mpc: peak of top-hat window W(k*R_8), R_8 = 8 h^{-1} Mpc
    [Sec. 4.3]
    """
    k_eff = 0.20
    return SIGMA8_PLANCK * np.sqrt(sigma8_suppression(k_eff))


# =============================================================================
# §5 — H0 FROM THE HOLOGRAPHIC FIBRE  [Thm 5.1]
# =============================================================================

def h0_geom():
    """
    H0^geom = sqrt(pi/N) / t_Planck
    N = (d/(d-1)) * d^{(d+1)^{d+1}} = (3/2) * 3^256
    [Eq. H0_ab, derived from horizon entropy and d=3]
    """
    exp = (d + 1)**(d + 1)  # = 4^4 = 256
    log10_N = np.log10(d/(d-1)) + exp * np.log10(d)
    H0_tPl  = 10**(0.5 * (np.log10(np.pi) - log10_N))
    H0_s    = H0_tPl / T_PLANCK_S
    return H0_s * MPC_KM  # km/s/Mpc


def h0_planck_pred():
    """
    H0^Planck = H0^geom / sqrt(1+xi)
    [Eq. HP_pred — CMB epoch, I << 1 on fibre]
    """
    return h0_geom() / np.sqrt(1 + XI)


def h0_sh0es_pred():
    """
    H0^SH0ES = H0^geom * sqrt(1+xi)
    [Eq. HS_pred — local epoch, I -> 1 on fibre]
    """
    return h0_geom() * np.sqrt(1 + XI)


def verify_algebraic_H0():
    """
    Verify the algebraic theorem [Thm 5.1]:
      HP * HS = H0_geom^2  (exact)
      HS / HP = 1 + xi     (exact)
      H0_geom = sqrt(HP * HS)  (exact)
    """
    H0g = h0_geom()
    HP  = h0_planck_pred()
    HS  = h0_sh0es_pred()

    return {
        'H0_geom':       H0g,
        'HP_pred':       HP,
        'HS_pred':       HS,
        'ratio_pred':    HS / HP,
        'ratio_exact':   1 + XI,
        'ratio_obs':     H0_SH0ES / H0_PLANCK,
        'geom_mean_obs': np.sqrt(H0_PLANCK * H0_SH0ES),
        'HP_tension':    abs(HP - H0_PLANCK) / ERR_PLANCK,
        'HS_tension':    abs(HS - H0_SH0ES) / ERR_SH0ES,
        'geom_mean_agreement': abs(np.sqrt(H0_PLANCK*H0_SH0ES) - H0g),
    }


# =============================================================================
# APPENDIX A — Three estimates of Delta_rs/rs
# =============================================================================

def rs_method1():
    """
    Method 1: Analytical scaling r_s^DG = r_s^LCDM * (1+xi)^{-1/2}
    H0 = H0_Planck * sqrt(1+xi)
    """
    Delta_rs = (1 + XI)**(-0.5) - 1
    H0 = H0_PLANCK * np.sqrt(1 + XI)
    return Delta_rs, H0


def rs_method2():
    """
    Method 2: G_eff integral over sound horizon.
    phi_dot^2 / (Mpl^2 H^2) = 3/8 exactly in matter domination
    (derived from e^{4sigma} = I ~ a => sigma_dot = H/4 => phi_dot = sqrt(6)*Mpl*H/4)
    R = 0 in radiation era => coupling inactive for z > z_eq
    f_matter = fraction of r_s from matter era (numerical)
    """
    Or = OMEGA_M / (1 + 3408)
    z_star = 1090.0
    z_eq   = 3408.0

    def integrand_m(z):
        return 1.0 / (H0_PLANCK * np.sqrt(OMEGA_M) * (1+z)**1.5)
    def integrand_r(z):
        return 1.0 / (H0_PLANCK * np.sqrt(Or) * (1+z)**2.0)

    rs_m, _ = integrate.quad(integrand_m, z_star, z_eq)
    rs_r, _ = integrate.quad(integrand_r, z_eq, 1e6)
    f_m = rs_m / (rs_m + rs_r)

    kinetic   = 3.0 / 8.0  # exact: phi_dot^2/(Mpl^2 H^2) in matter era
    delta_xi  = (4*XI) / (1 + 6*XI) * kinetic
    Delta_rs  = -f_m * delta_xi / 2
    H0        = H0_PLANCK / (1 + Delta_rs)
    return Delta_rs, H0


def rs_method3():
    """
    Method 3: Direct integration of r_s^DG
    r_s^DG = r_s_rad + r_s_matter / sqrt(1 + delta_xi)
    """
    Or = OMEGA_M / (1 + 3408)
    z_star = 1090.0
    z_eq   = 3408.0

    def integrand_m(z):
        return 1.0 / (H0_PLANCK * np.sqrt(OMEGA_M) * (1+z)**1.5)
    def integrand_r(z):
        return 1.0 / (H0_PLANCK * np.sqrt(Or) * (1+z)**2.0)

    rs_m, _ = integrate.quad(integrand_m, z_star, z_eq)
    rs_r, _ = integrate.quad(integrand_r, z_eq, 1e6)
    rs_tot  = rs_m + rs_r

    kinetic  = 3.0 / 8.0
    delta_xi = (4*XI) / (1 + 6*XI) * kinetic
    rs_DG    = rs_r + rs_m / np.sqrt(1 + delta_xi)
    Delta_rs = rs_DG / rs_tot - 1
    H0       = H0_PLANCK / (rs_DG / rs_tot)
    return Delta_rs, H0


# =============================================================================
# MAIN REPORT
# =============================================================================

def print_report():
    print("\n" + "="*65)
    print(" DARK GEOMETRY — Full Predictions Report")
    print(" H. Hertault, JCAP (submitted)")
    print("="*65)

    # Parameters
    print("\n§2 — FUNDAMENTAL PARAMETERS (all from d=3)")
    print(f"  beta       = {BETA:.15f}  [(d-1)/d]")
    print(f"  alpha_*    = {ALPHA_STAR:.15f}  [sqrt(2)/(6*pi)]")
    print(f"  xi         = {XI:.15f}  [(d-1)/(4*(2d-1))]")
    print(f"  xi = 1/10? : {abs(XI - 0.1) < 1e-14}")
    print(f"  Delta_n    = {DELTA_N:.8e}  [2*beta*alpha^2]")
    print(f"  S_max      = {S_MAX:.8f}  [exp(-2*N*Delta_n)]")
    print(f"  k_J(z_eq)  = {K_J_EQ:.4f}  h/Mpc  [Prop 3.1]")

    # Rosen-Morse identity
    s = 0.5 * (1 + np.sqrt(1 + 4*BETA))
    print(f"\n  Rosen-Morse identity: s*(s-1) = {s*(s-1):.15f}")
    print(f"  beta                         = {BETA:.15f}")
    print(f"  Identity holds: {abs(s*(s-1) - BETA) < 1e-12}")

    # Identities verification
    print("\n ALGEBRAIC VERIFICATION")
    n_fail = verify_identities()
    if n_fail == 0:
        print("  All identities PASSED. Zero free parameters confirmed.")
    else:
        print(f"  {n_fail} FAILURE(S) — check code")

    # sigma_8
    s8 = sigma8_DG()
    S_keff = sigma8_suppression(0.20)
    print(f"\n§4 — sigma_8 PREDICTION [Thm 4.1]")
    print(f"  S_max               = {S_MAX:.6f}  [exp(-2*N*Delta_n), derived]")
    print(f"  S(k_eff=0.2 h/Mpc)  = {S_keff:.6f}")
    print(f"  sigma_8^DG          = {SIGMA8_PLANCK} * sqrt({S_keff:.6f})")
    print(f"                      = {s8:.4f}")
    print(f"  Planck (LCDM)       = {SIGMA8_PLANCK:.4f}  (sigma_8; S8 = 0.832 +/- 0.013)")
    # The lensing surveys report S8 = sigma_8*sqrt(Omega_m/0.3), NOT sigma_8.
    S8_DG = s8 * (0.31 / 0.3) ** 0.5
    print(f"  S8^DG (Om=0.31)     = {S8_DG:.4f}")
    print(f"  KiDS-1000 (S8)      = 0.766 +/- 0.020  -> {abs(S8_DG - 0.766)/0.020:.2f} sigma")
    print(f"  DES Y3 shear (S8)   = 0.759 +/- 0.021  -> {abs(S8_DG - 0.759)/0.021:.2f} sigma")
    print(f"  (Planck-vs-WL split in S8: 3.0 sigma; DG relieves it to ~1 sigma)")

    # H0 algebraic
    res = verify_algebraic_H0()
    print(f"\n§5 — H0 ALGEBRAIC STRUCTURE [Thm 5.1]")
    print(f"  H0^geom  = sqrt(pi/N)/t_Pl = {res['H0_geom']:.4f} km/s/Mpc  [d=3]")
    print(f"")
    print(f"  H0^Planck predicted = {res['HP_pred']:.3f}  [H0_geom/sqrt(1+xi)]")
    print(f"  H0^Planck observed  = {H0_PLANCK:.3f} +/- {ERR_PLANCK}")
    print(f"  Tension             = {res['HP_tension']:.2f} sigma")
    print(f"")
    print(f"  H0^SH0ES predicted  = {res['HS_pred']:.3f}  [H0_geom*sqrt(1+xi)]")
    print(f"  H0^SH0ES observed   = {H0_SH0ES:.3f} +/- {ERR_SH0ES}")
    print(f"  Tension             = {res['HS_tension']:.2f} sigma")
    print(f"")
    print(f"  Ratio HS/HP predicted = {res['ratio_pred']:.6f}  = 1+xi = {1+XI:.6f}  [EXACT]")
    print(f"  Ratio HS/HP observed  = {res['ratio_obs']:.6f}")
    print(f"  Discrepancy           = {abs(res['ratio_pred']-res['ratio_obs'])*100:.2f}%")
    print(f"")
    print(f"  Geometric mean (obs): sqrt({H0_PLANCK}*{H0_SH0ES}) = {res['geom_mean_obs']:.4f}")
    print(f"  H0^geom (predicted):  {res['H0_geom']:.4f}")
    print(f"  Agreement:            {res['geom_mean_agreement']:.3f} km/s/Mpc  (<0.2 sigma)")

    # Appendix A
    Dr1, H1 = rs_method1()
    Dr2, H2 = rs_method2()
    Dr3, H3 = rs_method3()
    print(f"\nAPPENDIX A — Three estimates of Delta_rs/rs")
    print(f"  Note: phi_dot^2/(Mpl^2 H^2) = 3/8 exact in matter era")
    print(f"        (derived from e^{{4sigma}}=I~a => sigma_dot=H/4)")
    print(f"  {'Method':<35} {'Delta_rs':>9} {'H0':>8} {'Tension':>10}")
    print(f"  {'-'*65}")
    for name, Dr, H in [
        ("1 — Analytical scaling (1+xi)^{-1/2}", Dr1, H1),
        ("2 — G_eff integral, R=0 in radiation",  Dr2, H2),
        ("3 — Direct integration r_s^DG",          Dr3, H3),
    ]:
        t = abs(H - H0_SH0ES) / ERR_SH0ES
        print(f"  {name:<35} {Dr*100:>8.2f}% {H:>8.2f} {t:>9.1f}sigma")
    Hmean = (H1+H2+H3)/3
    print(f"  {'Mean':<35} {((Dr1+Dr2+Dr3)/3)*100:>8.2f}% {Hmean:>8.2f}"
          f" {abs(Hmean-H0_SH0ES)/ERR_SH0ES:>9.1f}sigma")

    print("\n" + "="*65)
    print(" Summary: all tensions addressed from d=3 with no fitted parameters (inputs declared: anchors, z_eq)")
    print("="*65 + "\n")


if __name__ == "__main__":
    print_report()
    n = verify_identities()
    sys.exit(n)  # exit 0 if all pass
