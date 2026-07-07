"""
dg_split_panels_for_book0.py
Regenerate the four single-panel figures that Book Zero expects, reusing the
exact plotting logic of dg_figures.py but as autonomous (one-panel) figures:

  fig1_suppression panel (a) -> fig_pk_suppression.png
  fig1_suppression panel (b) -> fig_scale_dep_gravity_v2.png
  fig2_tensions    panel (a) -> fig_sigma8_tension.png
  fig2_tensions    panel (b) -> fig_H0_tension.png

Output goes to OUTDIR (default ../book0_figs).
"""
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUTDIR = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                       '..', 'book0_figs'))
os.makedirs(OUTDIR, exist_ok=True)

# ---- Derived parameters (identical to dg_figures.py) ----
d          = 3
BETA       = (d - 1) / d
ALPHA_STAR = np.sqrt(2) / (6 * np.pi)
XI         = (d - 1) / (4 * (2*d - 1))
N_EFOLDS   = np.log(1 + 3408)
DELTA_N    = 2 * BETA * ALPHA_STAR**2
S_MAX      = np.exp(-2 * N_EFOLDS * DELTA_N)
K_J_EQ     = 0.049
SIGMA8_PLANCK = 0.811
H0_PLANCK     = 67.36

def S_of_k(k):
    x2 = (k / K_J_EQ)**2
    return (1 + S_MAX * x2) / (1 + x2)

def G_eff_ratio(k):
    x2 = (k / K_J_EQ)**2
    return 1 + 2 * ALPHA_STAR**2 / (1 + x2)

def sigma8_DG():
    return SIGMA8_PLANCK * np.sqrt(S_of_k(0.20))

def H0_DG():
    return H0_PLANCK * np.sqrt(1 + XI)

s8 = sigma8_DG()
H0 = H0_DG()

plt.rcParams.update({
    'font.family': 'serif', 'font.size': 11, 'axes.labelsize': 12,
    'axes.titlesize': 12, 'legend.fontsize': 9.5,
    'xtick.direction': 'in', 'ytick.direction': 'in',
    'xtick.top': True, 'ytick.right': True,
})
BLUE='#1f77b4'; RED='#d62728'; GREEN='#2ca02c'; ORANGE='#ff7f0e'; GRAY='#7f7f7f'

def save(fig, name):
    fig.tight_layout()
    fig.savefig(os.path.join(OUTDIR, name + '.png'), bbox_inches='tight', dpi=150)
    fig.savefig(os.path.join(OUTDIR, name + '.pdf'), bbox_inches='tight')
    plt.close(fig)
    print("saved", name)

k_arr = np.logspace(-3, 1, 500)

# ---- fig_pk_suppression : S(k) ----
fig, ax = plt.subplots(figsize=(6.4, 4.6))
ax.semilogx(k_arr, S_of_k(k_arr), color=BLUE, lw=2.2, label=r'$S(k)$ [DG]')
ax.axhline(1.0, color=GRAY, ls='--', lw=1, label=r'$\Lambda$CDM')
ax.axhline(S_MAX, color=BLUE, ls=':', lw=1.3, alpha=0.7, label=fr'$S_{{\max}} = {S_MAX:.4f}$')
ax.axvline(K_J_EQ, color=ORANGE, ls='-.', lw=1.3, label=fr'$k_J = {K_J_EQ}\ h\,\mathrm{{Mpc}}^{{-1}}$')
ax.axvline(0.20, color=RED, ls=':', lw=1.3, alpha=0.7, label=r'$k_\mathrm{eff}\ (\sigma_8)$')
ax.set_xlabel(r'$k\; [h\,\mathrm{Mpc}^{-1}]$')
ax.set_ylabel(r'$S(k) = P_\mathrm{DG}/P_{\Lambda\mathrm{CDM}}$')
ax.set_title('Power spectrum suppression')
ax.set_xlim(1e-3, 10); ax.set_ylim(0.86, 1.02)
ax.legend(loc='lower left', framealpha=0.9)
ax.text(0.97, 0.08, r'$S(k) = \frac{1 + S_{\max}(k/k_J)^2}{1+(k/k_J)^2}$' + '\n'
        + fr'$S_{{\max}} = e^{{-2N\beta\alpha_*^2}} = {S_MAX:.4f}$',
        transform=ax.transAxes, ha='right', va='bottom', fontsize=8.5,
        bbox=dict(boxstyle='round,pad=0.3', facecolor='white', alpha=0.85))
save(fig, 'fig_pk_suppression')

# ---- fig_scale_dep_gravity_v2 : G_eff/G ----
fig, ax = plt.subplots(figsize=(6.4, 4.6))
ax.semilogx(k_arr, G_eff_ratio(k_arr), color=GREEN, lw=2.2, label=r'$G_\mathrm{eff}(k)/G$ [DG]')
ax.axhline(1.0, color=GRAY, ls='--', lw=1, label='GR')
ax.axhline(1 + 2*ALPHA_STAR**2, color=GREEN, ls=':', lw=1.3, alpha=0.7,
           label=fr'$1+2\alpha_*^2 = {1+2*ALPHA_STAR**2:.5f}$')
ax.axvline(K_J_EQ, color=ORANGE, ls='-.', lw=1.3, label=fr'$k_J = {K_J_EQ}\ h\,\mathrm{{Mpc}}^{{-1}}$')
ax.set_xlabel(r'$k\; [h\,\mathrm{Mpc}^{-1}]$')
ax.set_ylabel(r'$G_\mathrm{eff}(k)/G$')
ax.set_title('Effective gravitational coupling')
ax.set_xlim(1e-3, 10)
ax.legend(loc='upper right', framealpha=0.9)
ax.text(0.03, 0.08, r'$\frac{G_\mathrm{eff}}{G} = 1 + \frac{2\alpha_*^2}{1+(k/k_J)^2}$',
        transform=ax.transAxes, ha='left', va='bottom', fontsize=9,
        bbox=dict(boxstyle='round,pad=0.3', facecolor='white', alpha=0.85))
save(fig, 'fig_scale_dep_gravity_v2')

# ---- fig_sigma8_tension : S8 forest plot ----
fig, ax = plt.subplots(figsize=(6.6, 4.7))
data_S8 = [
    ('Planck 2018 ($\\Lambda$CDM)', 0.832, 0.013, BLUE,   5),
    ('DES Y3 (cosmic shear)',       0.759, 0.021, GREEN,  4),
    ('KiDS-1000',                   0.766, 0.020, ORANGE, 3),
    ('HSC Y3',                      0.769, 0.031, 'tab:brown', 2),
    ('WL combined',                 0.764, 0.013, 'k',    1),
]
for label, val, err, col, y in data_S8:
    ax.errorbar(val, y, xerr=err, fmt='o', color=col, markersize=7, capsize=4, lw=1.8, label=label)
S8_lo = s8 * np.sqrt(0.31 / 0.3)
S8_hi = 0.783 * np.sqrt(0.315 / 0.3)
ax.axvline(S8_lo, color=RED, lw=2.5, label=fr'DG: $S_8 = {S8_lo:.3f}$ (analytic)')
ax.axvspan(S8_lo, S8_hi, alpha=0.13, color=RED, label=fr'DG band $[{S8_lo:.3f}, {S8_hi:.3f}]$')
ax.set_xlabel(r'$S_8 \equiv \sigma_8\sqrt{\Omega_m/0.3}$')
ax.set_yticks([1, 2, 3, 4, 5])
ax.set_yticklabels(['WL combined', 'HSC Y3', 'KiDS-1000', 'DES Y3\n(cosmic shear)',
                    'Planck 2018\n($\\Lambda$CDM)'], fontsize=8)
ax.set_xlim(0.70, 0.88); ax.set_ylim(0.2, 5.8)
ax.set_title(r'$\sigma_8$/$S_8$ tension (like-for-like, in $S_8$)')
ax.legend(loc='lower left', fontsize=7, framealpha=0.9)
ax.text(0.97, 0.04, 'DG vs WL: $0.6$\u2013$1.6\\sigma$;  Planck vs WL: $3.0\\sigma$',
        transform=ax.transAxes, ha='right', va='bottom', fontsize=8, color=RED,
        bbox=dict(boxstyle='round,pad=0.2', facecolor='white', alpha=0.85))
save(fig, 'fig_sigma8_tension')

# ---- fig_H0_tension : H0 forest plot ----
fig, ax = plt.subplots(figsize=(6.6, 4.7))
data_H0 = [
    ('Planck 2018 ($\\Lambda$CDM)', 67.36, 0.54, BLUE,  2),
    ('SH0ES 2022',                  73.04, 1.04, GREEN, 1),
]
for label, val, err, col, y in data_H0:
    ax.errorbar(val, y, xerr=err, fmt='o', color=col, markersize=7, capsize=4, lw=1.8, label=label)
ax.axvline(H0, color=RED, lw=2.5, label=fr'DG: $H_0 = {H0:.1f}$ (sound horizon)')
ax.axvspan(H0 - 1.5, H0 + 1.5, alpha=0.13, color=RED, label=r'$\pm 1.5$ km/s/Mpc')
ax.annotate('', xy=(73.04, 1.5), xytext=(H0 + 1.5, 1.5),
            arrowprops=dict(arrowstyle='<->', color='purple', lw=1.5))
ax.text((H0 + 1.5 + 73.04) / 2, 1.65, r'$\Delta \approx 2\ \mathrm{km/s/Mpc}$' + '\n(Boltzmann code)',
        ha='center', va='bottom', fontsize=8, color='purple')
ax.set_xlabel(r'$H_0\ [\mathrm{km\,s^{-1}\,Mpc^{-1}}]$')
ax.set_yticks([1, 2])
ax.set_yticklabels(['SH0ES 2022', 'Planck 2018\n($\\Lambda$CDM)'], fontsize=9)
ax.set_xlim(62, 78); ax.set_ylim(0.2, 2.8)
ax.set_title(r'$H_0$ tension (partial resolution)')
ax.legend(loc='upper left', fontsize=8, framealpha=0.9)
tension_H0 = abs(H0 - 73.04) / 1.04
ax.text(0.97, 0.04, fr'Tension: ${tension_H0:.1f}\sigma$ (from $4.8\sigma$)',
        transform=ax.transAxes, ha='right', va='bottom', fontsize=9, color=RED,
        bbox=dict(boxstyle='round,pad=0.2', facecolor='white', alpha=0.85))
save(fig, 'fig_H0_tension')

print("\nAll four Book-0 panels regenerated in", OUTDIR)
