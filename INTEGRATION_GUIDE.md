# Integration Guide: class_dg → CLASS

This document gives the step-by-step process to integrate the Dark Geometry
module into a working CLASS installation.

## Prerequisites

- CLASS_public master branch (tested with v3.x)
- gcc with C99 support
- The `class_dg/` module from this repository

## Step 1: Standalone validation

Before touching CLASS, verify that `class_dg` compiles and all identities
pass:

```bash
cd class_dg
make standalone
./test_dg
```

You should see "ALL TESTS PASSED" at the bottom.

## Step 2: Copy the DG module into CLASS

```bash
export CLASS_ROOT=/path/to/your/class_public-master
make install
```

This creates `$CLASS_ROOT/dg_module/` containing:
- `dark_geometry.h`
- `dark_geometry.c`
- `dg_boltzmann.h`
- `dg_boltzmann.c`

## Step 3: Apply the patches

The patches are in `patches/` and described in detail in each file.
Below is a summary.

### 3.1 Modify `include/background.h`

Add the DG header at the top, with all other includes:

```c
#include "dark_geometry.h"
```

Inside `struct background`, find a logical place (after the scalar field
parameters, around line 200) and add:

```c
  /* ----- Dark Geometry sub-module ----- */
  dg_struct dg;
```

### 3.2 Modify `source/background.c`

Add the include at the top:

```c
#include "dark_geometry.h"
```

Then **replace** the existing `V_scf`, `dV_scf`, `ddV_scf` functions at the
bottom of the file with the dispatching versions (see
`patches/02_background_patch.c`).

In `background_solve()`, just before `return _SUCCESS_`, add the block that
fills the DG observables (also in `patches/02_background_patch.c`).

### 3.3 Modify `source/input.c`

Add the include at the top:

```c
#include "dark_geometry.h"
```

In `input_read_parameters()`, after the existing scalar field parameter
parsing (search for `pba->scf_parameters_size`), add the DG parameter block
(see `patches/01_input_patch.c`).

### 3.4 Modify `source/thermodynamics.c`

Add the include at the top:

```c
#include "dark_geometry.h"
```

The choice is between two approaches for the r_s computation:

**Approach A (simple)**: modify the r_s integrand in
`thermodynamics_solve_with_recfast()` (or wherever `index_bg_rs` is
incremented). Replace:

```c
pvecback[pba->index_bg_rs] += sqrt(cs_squared) * dtau / sqrt(3.0);
```

with the DG-modified version from `patches/03_thermodynamics_patch.c`.

**Approach B (correct)**: modify H itself in `background_functions()` of
`background.c` (see Approach 2 in the patch file). This is cleaner but
propagates through every observable.

For first integration, use Approach A. For production, use Approach B.

### 3.5 Update the Makefile

In CLASS's main Makefile (`$CLASS_ROOT/Makefile`), find the line listing
source paths:

```Makefile
vpath %.c source:tools:main
```

Change it to:

```Makefile
vpath %.c source:tools:main:dg_module
```

Then add the DG object files to the `CLASS` variable. Find the line
listing background.o, thermodynamics.o, etc., and append:

```Makefile
dark_geometry.o dg_boltzmann.o
```

## Step 4: Compile CLASS with DG

```bash
cd $CLASS_ROOT
make clean
make -j 4 class
```

If the build fails, the most common issue is missing `dg_struct dg` in
`struct background` — the DG hooks try to access `pba->dg.*` fields.

## Step 5: Test with DG enabled

Copy the example .ini:

```bash
cp /path/to/class_dg/ini/dg_default.ini $CLASS_ROOT/test_dg.ini
cd $CLASS_ROOT
./class test_dg.ini
```

Look for the DG-specific output:

```
 -> DG: sigma at z*=1090: -1.730000
 ...
 r_s = 142.69 Mpc  (LCDM: 144.09)
 Delta r_s/r_s = -0.97% to -3.5%  (depending on integration accuracy)
```

The shift in `r_s` should match (within numerical precision) the value
predicted by the standalone test.

## Step 6: MCMC fitting (optional)

For parameter inference combining Planck CMB, SH0ES, KiDS-1000:

1. Install MontePython:
   ```bash
   git clone https://github.com/brinckmann/montepython_public.git
   ```

2. Add `use_dg = yes` to your `.param` file.

3. Set up the Planck, SH0ES, KiDS likelihoods.

4. Run a short chain to verify CLASS+DG works in inference mode:
   ```bash
   python montepython/MontePython.py run -p input/dg.param -o chains/dg_test --N 100
   ```

This is left as future work; the current integration validates the analytical
predictions but does not provide MCMC-tested likelihood code.

## Troubleshooting

### Compilation error: `dg_struct undefined`

Check that you've added `dg_struct dg;` to `struct background` in
`include/background.h`.

### Runtime error: `V_scf returned 0` for all phi

Check that `pba->dg.use_dg` is set to `_TRUE_` after parsing the .ini file.
Verify `use_dg = yes` is in your .ini.

### r_s shift is too small

The smoothstep approximation is conservative. For the full -4.7% shift,
use Approach B (modify H) instead of Approach A (modify r_s integrand).

### Missing data in `output/dg_test_*`

The DG module doesn't add new output files; it modifies existing ones.
Check that the standard CLASS output files (cl.dat, pk.dat) reflect the
DG cosmology by comparing against an LCDM baseline (`use_dg = no`).

## Validation checklist

After successful integration, verify:

- [ ] CLASS compiles without errors
- [ ] `./class test_dg.ini` runs to completion
- [ ] Output `pk.dat` differs from LCDM baseline at sub-Jeans scales
- [ ] Output `cl.dat` shows shifted acoustic peaks
- [ ] Background `H(z)` matches the standalone test predictions
- [ ] `r_s` value matches paper prediction within numerical accuracy
- [ ] Standalone identity tests still pass after CLASS integration

If any item fails, contact the author or open an issue on the repository.
