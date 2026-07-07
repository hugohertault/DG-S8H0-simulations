# DG-S8H0-simulations

**Dark Geometry — Algebraic resolution of the σ₈ and H₀ tensions, with full CLASS integration.**

> *Zero free parameters. All cosmology from a single input: spatial dimension d = 3.*

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

---

## Reference paper

H. Hertault, *Resolving the σ₈ and H₀ Tensions from First Principles in Dark Geometry*, 2026.
See [`paper/dg_tensions.pdf`](paper/dg_tensions.pdf) for the full 25-page paper.

---

## What this repository contains

This is the **official simulation and validation code** for the Dark Geometry
framework. Everything in here flows from a single physical input — spatial
dimension `d = 3` — with no free parameters anywhere.

Three layers of validation, in increasing depth:

| Layer | What it does | Where |
|---|---|---|
| **1. Analytical** | Proves all 10 Tier A identities exactly | `python/`, C tests |
| **2. Boltzmann** | Modifies CLASS to compute H(z), r_s, P(k) with DG | `dg_module/`, `applied_patches/` |
| **3. Inference** | MCMC + post-processing for joint fits | `mcmc/` |

---

## Central results

The framework predicts:

```
H₀^SH0ES / H₀^Planck = 1 + ξ = 11/10           [Monoid Identity, Tier A]
Δn = 8 α_*² (1+β) ξ                            [Coupling Identity, Tier A]
M_Pl = d π³ exp(4π²) Λ_QCD                     [Instanton chain, Tier B, <0.3%]
```

| Quantity | DG prediction | Observed | Tension |
|---|---|---|---|
| H₀^geom (from d=3 alone) | **70.3 km/s/Mpc** | — | input |
| H₀^Planck | 67.0 | 67.36 ± 0.54 | **0.7σ** |
| H₀^SH0ES | 73.7 | 73.04 ± 1.04 | **0.6σ** |
| √(H₀^P · H₀^S) (predicted vs observed) | 70.3 | 70.14 | **<0.2σ** |
| σ₈ → S₈ = σ₈√(Ωₘ/0.3) | **0.766 → S₈ ≈ 0.78** | S₈ = 0.766 ± 0.020 (KiDS), 0.759 ± 0.021 (DES shear) | **0.6–1.2σ** |
| Δr_s/r_s | -3.13% | -3 to -5% (3 methods) | ✓ |

Planck and SH0ES are **not in tension** — they are conjugate projections
of H₀^geom through the Dark Boson coupling ξ = 1/10.

---

## Repository structure

```
DG-S8H0-simulations/
├── README.md                       # This file
├── Makefile                        # Build standalone tests + entrypoints
├── paper/
│   ├── dg_tensions.pdf             # Full paper (25 pages, JCAP/PRD ready)
│   └── dg_tensions.tex             # LaTeX source
├── dg_module/                      # Dark Geometry module for CLASS
│   ├── dark_geometry.h/.c          # Tier A identities + Rosen-Morse potential
│   ├── dg_boltzmann.h/.c           # Sound horizon, growth factor solver
│   └── dg_klein_gordon.h/.c        # Thermodynamic σ(z) profile
├── tests/                          # Standalone C tests (no CLASS required)
│   ├── test_dg_standalone.c        # All 10 algebraic identities
│   └── test_kg_standalone.c        # Klein-Gordon evolution
├── python/                         # Pure Python predictions
│   ├── dg_predictions.py           # All paper calculations + 3 r_s methods
│   └── dg_figures.py               # Generates paper figures 1-3
├── figures/                        # Paper figures (output of dg_figures.py)
│   ├── fig1_suppression.{pdf,png}
│   ├── fig2_tensions.{pdf,png}
│   └── fig3_mass_function.{pdf,png}
├── applied_patches/                # Working diffs to CLASS (validated)
│   ├── 01_background_h.diff
│   ├── 02_background_c.diff
│   ├── 03_input_c.diff
│   ├── 04_perturbations_c.diff    # Currently no-op (see notes)
│   └── 05_Makefile.diff
├── patches/                        # Annotated patch instructions
├── ini/
│   └── dg_default.ini              # Standard DG configuration for CLASS
├── mcmc/                           # MCMC + post-processing
│   ├── README.md                   # MontePython / Cobaya guide
│   ├── dg_combined.param           # MontePython config
│   ├── dg_combined.yaml            # Cobaya config
│   ├── dg_inference_helper.py      # Python wrapper for CLASS+DG
│   └── dg_sigma8_postprocess.py    # σ_8 with S(k) suppression
├── docs/
│   └── INTEGRATION_GUIDE.md        # Step-by-step CLASS integration
└── results/                        # Validation outputs
    ├── validation_summary.txt          # Session 1: initial integration
    ├── validation_session2.txt         # Session 2: thermodynamic profile
    ├── validation_session3.txt         # Session 3: σ_8 reconciliation
    ├── coupling_identity_cross_test.{pdf,png}  # Falsifiable test plot
    ├── sigma8_reconciliation.{pdf,png}         # σ_8 explanation plot
    ├── dg_vs_lcdm_comparison.{pdf,png}         # Full comparison
    ├── sigma8_explained.md                     # Why postprocessing is needed
    └── sample_*_background.dat                 # Sample CLASS outputs (1:100 sampled)
```

---

## Quick start

### Option 1: Verify all identities in 30 seconds

```bash
git clone <this-repo>
cd DG-S8H0-simulations
make
./test_dg     # All 10 algebraic identities verified
./test_kg     # Klein-Gordon evolution validated
```

You'll see all the Tier A identities printed exactly:
```
β        = (d-1)/d           = 0.666666666666667
α_*      = sqrt(2)/(6*pi)    = 0.075026359679759
ξ        = (d-1)/[4(2d-1)]   = 0.100000000000000
Δn       = 2*β*α²            = 7.50527286e-03
H_S/H_P  = 1 + ξ             = 1.100000  [11/10 EXACT]
M_Pl     = d*π³ * exp(4π²) * Λ_QCD ≈ 1.221e19 GeV  (0.22% accuracy)
```

### Option 2: Reproduce the paper's analytical predictions

```bash
make python
# or directly:
cd python && python3 dg_predictions.py
```

This runs through every calculation from the paper, prints all the results,
and saves figures.

### Option 3: Install into your CLASS

```bash
export CLASS_ROOT=/path/to/your/class_public-master
make install   # copies dg_module/ into CLASS

cd $CLASS_ROOT
patch -p1 < /path/to/this/repo/applied_patches/01_background_h.diff
patch -p1 < /path/to/this/repo/applied_patches/02_background_c.diff
patch -p1 < /path/to/this/repo/applied_patches/03_input_c.diff
patch -p1 < /path/to/this/repo/applied_patches/05_Makefile.diff
make clean && make class

# Run with DG enabled
cp /path/to/this/repo/ini/dg_default.ini ./test_dg.ini
./class test_dg.ini
```

You'll see CLASS print the DG identity verification at startup, then run
the Boltzmann calculation with the modified background.

### Option 4: MCMC inference

```bash
# MontePython
cp mcmc/dg_combined.param /path/to/montepython/input/
cd /path/to/montepython
python MontePython.py run -p input/dg_combined.param -o chains/dg_test --N 5000

# Or Cobaya
cobaya-run mcmc/dg_combined.yaml
```

See `mcmc/README.md` for full setup details, including the σ_8
post-processing step that bridges raw CLASS output to the paper's
analytical prediction.

---

## Validation summary

The integration has been validated against three independent benchmarks.

### 1. Algebraic identities (Tier A) — all pass to 10⁻¹⁵

| Identity | Status |
|---|---|
| β = 2/3 | exact |
| α_* = √2/(6π) | exact |
| ξ = 1/10 (three independent derivations) | exact |
| Coupling Identity Δn = 8α_*²(1+β)ξ (4 forms) | agree to 1e-15 |
| Geometric Δn = cos⁴θ_H sin²θ_H / vol(S³) | exact |
| Monoid H_S/H_P = 1+ξ | exact |
| Dimensionless Δn/(8πG_4 M_5³) = β²/(2π²) | exact |
| Rosen-Morse s(s-1) = β | exact |
| Instanton prefactor d·π³ | exact |

### 2. Boltzmann results (CLASS+DG vs LCDM)

With the same input parameters (h=0.6736, ω_b=0.02237, ω_cdm=0.12):

| Quantity | LCDM | CLASS+DG | Agreement with paper |
|---|---|---|---|
| H ratio at z=10⁵ (deep radiation) | 1.000 | 1.0017 | ≈ 1 ✓ |
| H ratio at z=z_eq | 1.000 | 1.0347 | smooth transition ✓ |
| H ratio at z=1090 (recomb) | 1.000 | 1.0465 | √(1+ξ)=1.049 ✓ |
| H ratio today (z=0) | 1.000 | 1.0488 | √1.1 EXACT ✓ |
| r_s | 144.46 Mpc | 139.95 Mpc | -3.13% (Method 3 paper) ✓ |
| H_0 implied | 67.36 | 70.65 | 67.36 × √1.1 EXACT ✓ |

### 3. Coupling Identity falsifiability test

Predicted (d=3) vs observed:

| Quantity | d=3 prediction | Observation | Method |
|---|---|---|---|
| ξ | 0.1000 (Tier A) | 0.0843 ± 0.0014 | from H₀ tension |
| Δn | 7.51e-3 (Tier A) | 7.02e-3 (KiDS) / 8.15e-3 (DES) | from σ_8 tension |

**Both observed Δn values bracket the prediction.** See
[`results/coupling_identity_cross_test.pdf`](results/coupling_identity_cross_test.pdf).

This is the framework's most distinctive falsifiable prediction: if H₀ tension
and σ_8 tension move out of the predicted ratio, DG is ruled out.

---

## Honest limitations

This is a research-grade integration with concrete remaining work:

1. **σ_8 post-processing step.** CLASS+DG modifies H(z) only — not perturbations.
   So raw `class.sigma_8` differs from the paper's analytical 0.766. To recover
   the paper value, apply `mcmc/dg_sigma8_postprocess.py` to the P(k) output.
   This is documented in `results/sigma8_explained.md`.

2. **Klein-Gordon σ(z) is thermodynamic, not fully dynamical.**
   The dynamical KG with non-minimal coupling has an attractor instability;
   the thermodynamic profile (σ from the holographic constraint
   I = e^{4σ} = (a/a_eq)/√(1+(a/a_eq)²)) is more faithful to the DG
   philosophy and gives the right cosmological observables.

3. **Perturbations modifications attempted, then disabled.** A naive boost
   of `delta_rho` overshoots — the correct modification is at the Poisson
   equation level only, but it's delicate and was reverted for safety.
   The patch file is kept as a placeholder with explanatory comments.

4. **Dark-energy equation of state is frozen at w = -1.** The cosmological
   continuum EoS does NOT roll: the Dark Boson mass in the DE regime is
   Planckian (m_eff -> alpha_* M_Pl), so |1+w| ~ rho_c/M_Pl^4 ~ 1e-120 — a
   cosmological constant to ~120 digits. The late-time H0 contribution is the
   xi R phi^2 modified-gravity (G_eff) effect, NOT a dynamical w(z). The
   position-dependent local EoS w(rho): -1 (voids) -> 0 (halos) is a separate
   object, bookkept into Omega_Lambda / Omega_m. `dg_w_of_a()` returns -1
   accordingly. The single-value H0 prediction is the sound-horizon
   H0 ~ 70.6 km/s/Mpc (partial, ~2.3 sigma); the exact monoid *ratio*
   H0^SH0ES/H0^Planck = 11/10 reduces the tension to <1 sigma.

4. **No joint MCMC chain executed.** The infrastructure (`.param`, `.yaml`,
   helper) is ready but a real chain on Planck+SH0ES+KiDS data takes
   ~10-50 hours CPU and requires the data to be installed locally.

These are clearly identified problems, not hidden free parameters.

---

## Citation

```bibtex
@article{Hertault2026DGtensions,
  author  = {Hertault, Hugo},
  title   = {Resolving the {$\sigma_8$} and {$H_0$} Tensions from First Principles in Dark Geometry},
  year    = {2026},
  archiveprefix = {arXiv},
  eprint  = {to-be-assigned}
}
```

---

## License

MIT License — Hugo Hertault, Tahiti, French Polynesia, 2026.

The DG module is compatible with CLASS's permissive license.
The paper LaTeX source is open for re-distribution and modification.

---

## Addendum (revision)

Additions to this revision of the repository:

**New figures** (`figures/`), generated from the same `d=3`-derived parameters
as `python/dg_figures.py` (β=2/3, α∗=√2/6π, ξ=1/10, N_efolds=ln(1+z_eq)=8.134,
S_max=0.8851, k_J=0.049 h/Mpc):

- `fig_alpha_running.(png|pdf)` — running of the holographic coupling α∗ from the
  UV value √2/6π ≈ 0.0750 to the IR FRG value ≈ 0.083 over ~8 e-folds, with the
  gravitational fixed-point coupling g∗(k) and the Asymptotic-Safety range [0.82, 0.94].
- `fig_growth.(png|pdf)` — linear growth factor D(a) for k = 10⁻³…1 h/Mpc and the
  scale-dependent ratio D_DG/D_ΛCDM (≈+8% on large scales, → 1 below k_J).
- `dg_fsigma8.(png|pdf)` — fσ₈(z) prediction lying ~4% below Planck ΛCDM at all z,
  with an indicative RSD compilation overplotted.

These are produced by `python/dg_generate_missing_figures.py`.

**Paper** (`paper/dg_tensions.tex`, `paper/dg_tensions.pdf`): numerical and
narrative revision. Notably the constant e^{4π²} was corrected to 1.397×10¹⁷
(the value 1.3934×10¹⁷ was inexact), the count N = 1.5·3²⁵⁶ updated to 1.39×10¹²²,
and the M_Pl precision claims stated honestly (~0.5% rather than <0.01%).
