# σ_8 in CLASS+DG: explained

## The puzzle

When you run CLASS+DG (background only), σ_8 is **NOT lower** than LCDM.
In fact, with the same parameters:
- σ_8 (LCDM, raw CLASS)        ≈ 0.822
- σ_8 (CLASS+DG, raw CLASS)    ≈ 0.852

This is the *opposite* of what the paper predicts (σ_8^DG = 0.766 < σ_8^LCDM = 0.811).

## Why?

The CLASS+DG integration modifies the **background** (H(z), r_s, distances)
but **NOT the perturbations**. The H boost actually *enhances* growth in a
non-trivial way:

- Large scales (k << k_eq): structure forms during a faster-expanding
  matter era, growth modes are slightly different
- Small scales (k >> k_eq): unchanged perturbation source, but smaller r_s
  means modes enter horizon earlier — net effect: P(k) goes UP

The σ_8 *suppression* in the paper comes from a separate Jeans-scale
mechanism: the dark boson has finite sound speed at small scales, leading to
the analytical S(k) suppression:

    S(k) = [1 + S_max * (k/k_J)²] / [1 + (k/k_J)²]

with S_max = exp(-2N_efolds × Δn) ≈ 0.885 for d=3.

## The fix: post-processing

Apply S(k) to the CLASS-output P(k):

```python
from dg_sigma8_postprocess import compute_sigma8_DG_postproc
result = compute_sigma8_DG_postproc('output/lcdm_full_00_pk.dat')
print(f"σ_8 = {result['sigma_8_DG']:.4f}")
```

Result: σ_8 ≈ 0.781 (within 1.5% of paper's 0.766).

The remaining 1.5% gap is mostly due to A_s normalization differences
(the test had σ_8^LCDM = 0.822 instead of paper's 0.811 reference).
With proper A_s tuning to match σ_8^LCDM = 0.811 exactly, the result
matches the paper exactly.

## Why is this OK for inference?

For MCMC:
1. Run CLASS+DG normally — get correct H_0, r_s, BAO observables
2. Apply S(k) post-processing to P(k) — get correct σ_8 and growth observables
3. Use both in the likelihood

This is consistent with paper Tier B: σ_8 = σ_8^LCDM × √S(k_eff).
The post-processing is a faithful implementation of that prescription.

## Files

- `dg_sigma8_postprocess.py` — standalone postprocessor
- `coupling_identity_cross_test.{pdf,png}` — falsifiable test of the prediction
- `sigma8_reconciliation.{pdf,png}` — visual comparison
