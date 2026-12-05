# Running Pseudopotential Calculations with `madqc`

`madqc` supports **Goedecker–Teter–Hutter (GTH)** dual-space separable norm-conserving pseudopotentials (including Hartwigsen–Goedecker–Hutter, HGH, relativistic extensions) as well as **Model Core Potentials (MCP)**. Pseudopotentials replace the singular $-Z/r$ nuclear attraction and tightly bound core electrons with a smooth effective potential and short-ranged nonlocal projectors, substantially reducing the number of orbitals and the multiresolution grid refinement needed near heavy nuclei.

---

## 1. Quick Start: Specifying Pseudopotentials in `madqc`

There are two ways to enable GTH pseudopotentials in a `madqc` input file:

### Option A: Mixed All-Electron / Pseudopotential Calculation (Per-Atom `ps` Prefix)
To apply pseudopotentials only to specific atoms (for example, heavy atoms while keeping hydrogen all-electron), prefix the atomic symbol in the `geometry` block with `ps` (case-insensitive, e.g., `psO`, `psC`, `psMg`):

```text
dft
  xc pbe
  L 30.0
  k 8
  protocol [1e-4, 1e-6]
end

geometry
  units bohr
  no_orient true
  psO  0.00000000000000  0.00000000000000  0.71002389091700
  H   -1.42650808202133  0.00000000000000 -0.35501194545850
  H    1.42650808202133  0.00000000000000 -0.35501194545850
end
```

In this mode:
- Atoms prefixed with `ps` (`psO`) have their nuclear charge replaced by the valence charge $Z_{\text{eff}}$ from the GTH parameter file ($Z_{\text{eff}} = 6$ for oxygen, removing the $1s^2$ core) and experience the GTH local + nonlocal pseudopotential.
- Standard atomic symbols (`H`) are treated as **all-electron** atoms with their smoothed point-nuclear Coulomb attraction and core electrons intact.
- Nuclear-nuclear repulsion, nuclear dipole moments, and nuclear gradients automatically use $Z_{\text{eff}}$ on pseudo-atoms and $Z$ on all-electron atoms.

---

### Option B: All-Atom Pseudopotential Calculation (`psp_calc true`)
To apply GTH pseudopotentials to **all** atoms in the molecule without modifying the atomic symbols in `geometry`, set `psp_calc true` inside the `geometry` block (madqc refuses the `dft` block's copy):

```text
dft
  xc lda
  L 30.0
  k 8
  protocol [1e-4, 1e-6]
end

geometry
  units bohr
  no_orient true
  psp_calc true
  Be 0.0 0.0 0.0
end
```

---

## 2. Supported DFT Exchange-Correlation Functionals and Parameter Files

GTH pseudopotentials in MADNESS are parameterized for specific exchange-correlation functionals:

| `xc` Setting in `dft` | Default GTH XML File | Parameter Source | Elements Covered |
| :--- | :--- | :--- | :--- |
| `lda` | `gth.xml` | Goedecker–Teter–Hutter (1996) / Hartwigsen–Goedecker–Hutter (1998) LDA (Padé/VWN5) parameters | $Z = 1\text{ (H)}$ to $Z = 86\text{ (Rn)}$ |
| `pbe` | `gth_pbe.xml` | Krack (2005) / CP2K GTH-PBE parameters | $Z = 1\text{ (H)}$ to $Z = 86\text{ (Rn)}$ |

### Automatic Selection & Custom Override (`psp_file`)
- By default (`psp_file none` in `geometry`), `madqc` automatically selects `gth_pbe.xml` when `xc` contains `pbe` (case-insensitive) and `gth.xml` otherwise.
- You can explicitly override the GTH XML file in the `geometry` block using `psp_file`:
  ```text
  geometry
    psp_file /path/to/custom_gth.xml
    ...
  end
  ```
- **Data Directory Lookup**: `madqc` searches for `gth.xml` and `gth_pbe.xml` in:
  1. The current working directory (or an explicit path if `psp_file` contains `/`),
  2. The directory specified by the `MRA_CHEMDATA_DIR` environment variable,
  3. The compiled-in `MRA_CHEMDATA_DIR` installation directory (`src/madness/chem`), and
  4. `src/apps/moldft/` in the source tree.

---

## 3. Model Core Potentials (`core_type mcp`)

In addition to GTH pseudopotentials, `madqc` also supports **Model Core Potentials (MCP)** (stored in `src/madness/chem/mcp` and `mcp_guess`) for all-atom core-potential calculations:

```text
dft
  xc lda
  core_type mcp
  ...
end
```

---

## 4. Directory Contents and Benchmark Suite

This directory (`src/apps/madqc/PS`) contains benchmark inputs, outputs, and verification scripts comparing `madqc` against **NWChem `nwpw` (`pspw`)** (aperiodic plane-wave DFT with identical GTH pseudopotentials on heavy atoms and Coulomb potential on all-electron H):

- `README.md`: This user guide.
- `DETAILS.md`: Technical documentation of the pseudopotential implementation, bugs fixed, capabilities, and complete numerical comparison tables.
- `madqc/`: Input (`.in`) and reference output (`.out`) files for `madqc` across 8 test configurations (`be`, `ne`, `mg`, `water`, `water2`, `methane`, `ethylene` with AE H, and `ethylene_allpsp` with all-atom GTH pseudopotentials) for both `lda` and `pbe` (16 calculations total).
- `nwchem/`: Input (`.nw`) and reference output (`.out`) files for NWChem `pspw`.
- `run_and_compare.py`: Script to run `madqc` on the benchmark suite (or compare existing outputs) and verify numerical agreement against the reference `madqc` and NWChem results.

### Threading & Avoiding Core Oversubscription (`MAD_NUM_THREADS`)

MADNESS uses spin-locks in its task-queue thread pool, so oversubscribing CPU cores (or letting BLAS/OpenMP spawn nested threads) can cause severe slowdowns. When running `madqc` directly, always restrict the MADNESS thread count via `MAD_NUM_THREADS` and set `OMP_NUM_THREADS=1` and `MKL_NUM_THREADS=1`:
```bash
export MAD_NUM_THREADS=4
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
```
`run_and_compare.py` sets these automatically (controllable via `--threads`, default `4`).

### Running the Verification Script

To compare the existing outputs against the reference values without re-running `madqc`:
```bash
python3 run_and_compare.py --compare-only
```

To run `madqc` on all benchmark inputs (or selected tests) and compare against the reference results:
```bash
python3 run_and_compare.py --madqc /path/to/madqc --threads 4
# Or run specific systems:
python3 run_and_compare.py --madqc /path/to/madqc --threads 4 --tests be_lda ne_lda ethylene_allpsp_lda ethylene_allpsp_pbe
```

### Results on madqc's default convergence targets

The reference outputs were run with `dconv 1e-6`. For a like-for-like
comparison the inputs in `madqc/` write the limits that `dconv 1e-6` meant at
the final protocol level: `convergence.bsh_residual 5e-6` and
`convergence.density_change max(5, natom) * 1e-6` (5e-6, or 6e-6 for the
six-atom ethylene and water dimer). madqc's defaults alone would stop earlier
(5e-4 at the final level). Each run's `results.json` and `summary.txt` are kept beside the
reference output as `madqc/<case>.results.json` and `madqc/<case>.summary.txt`;
the `madqc/<case>.out` files are the original reference outputs, unchanged
(they were run with `dconv`, which this madqc no longer takes).

Runs of 2026-12-04 on 4 MPI processes x 10 threads, with the limits above. "Reference" is the total
energy in `madqc/<case>.out`; "This madqc" is `total_energy` in
`madqc/<case>.results.json`; the last two columns are that run's final BSH
residual and density change (Ha, and the density-change metric of
`results.json`).

| Case | Reference (Ha) | This madqc (Ha) | Difference (Ha) | Final BSH residual | Final density change |
|---|---|---|---|---|---|
| `be_lda` | -0.991244571 | -0.991244571 | +1.0e-10 | 2.2e-06 | 1.5e-07 |
| `be_pbe` | -14.535436492 | -14.535436493 | -8.0e-10 | 3.5e-07 | 1.6e-06 |
| `ne_lda` | -34.856672012 | -34.856672009 | +3.4e-09 | 2.3e-07 | 2.3e-06 |
| `ne_pbe` | -35.052450857 | -35.052450870 | -1.3e-08 | 8.5e-07 | 1.5e-06 |
| `mg_lda` | -0.833024484 | -0.833024484 | -4.1e-10 | 3.9e-06 | 9.0e-07 |
| `mg_pbe` | -0.785545229 | -0.785545229 | +3.7e-10 | 5.9e-07 | 5.6e-07 |
| `water_lda` | -17.186462960 | -17.186462940 | +2.0e-08 | 1.9e-06 | 3.4e-06 |
| `water_pbe` | -17.224214177 | -17.224264574 | -5.0e-05 | 4.7e-06 | 2.8e-06 |
| `water2_lda` | -34.384950773 | -34.384950773 | +2.9e-10 | 3.1e-06 | 3.8e-06 |
| `water2_pbe` | -34.456564373 | -34.456540813 | +2.4e-05 | 3.6e-06 | 3.7e-06 |
| `methane_lda` | -8.038243505 | -8.038243508 | -3.2e-09 | 3.7e-06 | 5.0e-06 |
| `methane_pbe` | -8.078403681 | -8.078403638 | +4.3e-08 | 1.3e-06 | 3.5e-06 |
| `ethylene_lda` | -13.696417768 | -13.696417745 | +2.3e-08 | 2.0e-06 | 1.8e-06 |
| `ethylene_pbe` | -13.729293145 | -13.729293172 | -2.7e-08 | 7.9e-07 | 2.8e-06 |
| `ethylene_allpsp_lda` | -13.695742023 | -13.695742066 | -4.3e-08 | 1.9e-06 | 1.7e-06 |
| `ethylene_allpsp_pbe` | -13.728522516 | -13.728522526 | -9.6e-09 | 7.0e-07 | 2.6e-06 |

Fourteen cases agree to 4.3e-8 Ha or better. `water_pbe` (-5.0e-5) and
`water2_pbe` (+2.4e-5) differ more, although both runs met their limits and
both reference outputs report convergence. The difference is where each run
stops, not the calculation: plain upstream master (`0b5795bcf`) with the
original input follows the same iterations to about 1e-7 Ha, and at the fine
level both alternate between about -17.2242142 and -17.2242646 from one update
to the next while the residual and density change are already near 5e-6. This
madqc keeps iteration 8 (-17.224264574); upstream's legacy loop applies one more
update and reports iteration 9 (-17.224214177, the reference). All-electron
water with PBE agrees between the two builds to 1e-9 Ha.

`python3 run_and_compare.py --compare-only` prints these stored results next to
the reference and NWChem columns; `--store` replaces them after a new run.
