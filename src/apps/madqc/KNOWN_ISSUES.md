# madqc: known issues

Problems known in this version that are not fixed yet. Each entry says what
fails, why (with the place in the code), and what to try first.

## Pseudopotentials

**What fails.** A ground state with pseudopotentials does not run through
`madqc`. That covers `psp_calc true` in the molecule block and any pseudo-atom
(an atom written `ps<symbol>`, for example `psNe`). `madqc` now refuses such an
input at input time, before any run folder is created:

```text
pseudopotentials are not supported through madqc in this version: the molecule block asks for them (`psp_calc true`). See KNOWN_ISSUES.md beside the madqc README.
```

Without that refusal, the run failed in two places, one after the other:

1. **The potential file is looked for in the working folder.** The molecule
   reader reads the GTH potentials from `gth.xml` in the current directory
   (`Molecule::get_structure`, `src/madness/chem/molecule.cc`, the loop that
   calls `get_charge_from_file("gth.xml", ...)`). The ground state reads the
   molecule again in its own folder, `<run>/analysis/ground_state`, and
   `GTHPseudopotential::make_pseudo_potential`
   (`src/madness/chem/gth_pseudopotential.h`) loads `gth.xml` from there as well.
   A copy is in `src/apps/moldft/gth.xml`, and nothing puts it in either place.
   Without the file, the read fails and the molecule constructor
   (`Molecule::Molecule(World&, const commandlineparser&)`, `molecule.cc`) turns
   the error into `faulty molecule input`, which hides the cause.
2. **With the file in place, the ground state crashes in the initial guess.**
   The crash is a null function in `operator+`:

   ```text
   #0  madness::FunctionImpl<double, 3ul>::get_tensor_type() const
   #1  madness::operator+<double, double, 3ul>(Function const&, Function const&)
   #2  madness::SCF::initial_guess_ao_eigenvectors(World&, Tensor<double>&, Tensor<double>&)
   #3  madness::SCF::initial_guess(World&)
   #4  madness::run_scf(World&, SCF&)::{lambda()#1}::operator()() const
   #5  madness::run_scf(World&, SCF&)
   #6  madness::SCFApplication<madness::moldft_lib>::run(path const&)
   #7  qcapp::SinglePointDriver::execute(path const&, StepContext&)
   #8  qcapp::Workflow::run(std::string, bool)
   #9  madqc::run_workflow(World&, commandlineparser const&, std::optional<RunSummaryTarget>*)
   #10 main
   ```

   (Release build at `1edc3f8ad`, Ne with `psp_calc true` and `protocol [1e-4]`,
   one thread, `gth.xml` in the launch folder and in `analysis/ground_state`.)

   Cause: `psp_calc true` does not make the molecule's `pure_ae` false. The
   molecule's `pure_ae` defaults to true, and nothing derives it from
   `psp_calc` (only the dft block's retired copy of `pure_ae` is derived, in
   `CalculationParameters::set_derived_values`, and only from pseudo-atoms).
   `SCF::make_nuclear_potential` (`src/madness/chem/SCF.cc`) builds the local
   pseudopotential only when `!molecule.parameters.pure_ae()`, and skips the
   all-electron nuclear potential when `psp_calc` is true. So neither potential
   exists. `SCF::initial_guess_ao_eigenvectors` then takes the `psp_calc`
   branch, `vnuc = gthpseudopotential->vlocalpot()` is an empty function, and
   `vnuc + apply(*coulop, rho)` dereferences it.

   Check: the same deck with `pure_ae false` written in the molecule block runs
   through `madqc` (with `gth.xml` in both folders) and converges in 6 updates
   to E = -34.69490 Eh (HF, GTH valence Ne, `protocol [1e-4]`).

**What to try first.**

1. Derive the molecule's `pure_ae` from its atoms: false when `psp_calc` is
   true or any atom is a pseudo-atom. That is a few lines in
   `Molecule::get_structure` after the pseudo-atom flags are set
   (`parameters.set_derived_value("pure_ae", false)`, and the same after
   `from_json`). Then check the population analysis and the other `pure_ae`
   readers in `SCF.cc`.
2. Give the potential file one place: read it by an absolute path resolved at
   input time (or from the MRA chemistry data directory, next to the other data
   files) instead of the working folder, and report a missing file by name.
3. Then lift the refusal (`madqc_input_rules` in
   `src/madness/chem/ParameterManager.hpp`) and add a qctest case.

**Standalone moldft.** There is no standalone `moldft` executable in this
version. It was removed in `8a87b4aaa`, and `src/apps/moldft` builds only
`testpg` and `testperiodicdft`. So pseudopotentials have no working route
outside `madqc` either. The pseudopotential code itself (`gth_pseudopotential.h`,
the `pure_ae`/`psp_calc` branches in `SCF.cc`) was not changed.

## Geometry optimization of the ground state

**What fails.** `madqc --optimize --wf=scf` stops at the second geometry with

```text
checkpoint record: SCF model differs from the saved state; use a new output prefix or an explicit seed
```

The three qctest cases `scf_lih_optimize`, `scf_lih_optimize_tight` and
`scf_h2o_lda_optimize` fail this way and are registered as expected to fail.
`--optimize --wf=nemo` works.

**Why.** Every geometry of the optimization runs the ground state in the same
run folder, so the second geometry finds the first one's saved state in
`states/ground_state/`. `SCFCheckpoint::plan` (`src/madness/chem/SCFCheckpoint.cc`)
refuses a saved state whose model differs from the request. The model
(`scf_model_settings`, `src/madness/chem/SCFScientificSettings.cc`) includes
the molecule, and the geometry has changed. The optimizer re-enters the ground
state through `OptimizeDriver` (`src/madness/chem/Drivers.hpp`).

**What to try first.** Make the optimizer, not the restart rules, handle the
new geometry: at each new geometry, set the saved state aside (the
`restart none` path) and start from the previous geometry's orbitals as an
explicit seed, so the lineage says where they came from. Another option is one
node folder per geometry step. Either way, `SCFCheckpoint::plan` keeps refusing
a different model for an ordinary restart.

## A single-threaded run hangs at shutdown

**What fails.** With `MAD_NUM_THREADS=0`, a run writes all of its output and
then spins at 100% of one core in `madness::finalize()` and never exits. Seen
5 times out of 5 on two builds (at `787aaf023` and later), on dd (aarch64,
Pthreads backend). Runs with one or more pool threads exit normally. Use at
least `MAD_NUM_THREADS=1`.

**Why.** Not found yet. The stack is `main` → `madness::finalize()` →
`ThreadPool::end()` (`src/madness/world/thread.cc`), in the busy wait
`while (instance_ptr->nfinished != instance_ptr->nthreads);`. With no pool
threads that wait should end at once, so either `nthreads` is not 0 at that
point, or a thread that never ends is counted.

**What to try first.** Reproduce with a small `--wf=scf` deck at
`MAD_NUM_THREADS=0`. In gdb at the spin, print `nthreads` and `nfinished`. Then
check how `MAD_NUM_THREADS=0` becomes the pool size (`ThreadPool::default_nthread`
and the pool constructor in `thread.cc`). This belongs to the MADWorld runtime,
not to `madqc`.
