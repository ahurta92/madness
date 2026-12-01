# madqc: known issues

Problems known in this version that are not fixed yet. Each entry says what
fails, why (with the place in the code), and what to try first.

## Pseudopotentials: only the ground state runs

**What is refused.** A pseudopotential ground state (`psp_calc true`, or an atom
written `ps<symbol>`) runs through `madqc --wf=scf` and is checked by the qctest
cases `scf_ne_psp` and `scf_ne_psatom`. Everything else on a pseudopotential ground state is refused
at input time, before any run folder is created:

- `--wf=response`, `nemo`, `cis`, `cc2`, `mp2` and `oep`;
- `--optimize` (with any workflow);
- the population analysis (`population` in the dft block), which needs an
  all-electron calculation.

The workflows give, for example:

```text
`--wf=response` on a pseudopotential ground state has never been run and is not a supported feature of madqc in this version: the molecule block asks for pseudopotentials (`psp_calc true`). Only the ground state, `--wf=scf`, runs with pseudopotentials. See KNOWN_ISSUES.md beside the madqc README.
```

**Why.** None of these has ever been run on a pseudopotential ground state, so
nothing says whether they are right. The refusal is
`pseudopotential_workflow_error` in `src/madness/chem/ParameterManager.hpp`. Some
are known not to work as written: the response builds its ground-state
potential from the all-electron nuclear potential alone
(`scf_->potentialmanager->vnuclear()` in `src/apps/molresponse/GroundState.cpp`,
which a pseudopotential run never builds) and nothing in `src/apps/molresponse`
applies the GTH potential; the `Nuclear` operator of the nemo-based methods
(`src/madness/chem/SCFOperators.cc`) checks `pure_ae`; and the population
analysis projects all-electron atomic basis functions
(`CalculationParameters::set_derived_values`, the `population` check, from
commit `1edc3f8ad`).

**What to try first.** Take one workflow at a time, response first: give it the
pseudopotential (local and non-local parts) where it now builds the nuclear
potential, add a case checked against an independent number, and only then
remove that workflow from the refusal.

**Fixed in step 6.3b.** Two causes made every pseudopotential run fail before:
`psp_calc true` never made the molecule's `pure_ae` false, so no potential was
built and the initial guess crashed on an empty function; and `gth.xml` was
looked for in the working directory (the ground state's folder under madqc), so
the run stopped with `faulty molecule input`. Now `Molecule::apply_pseudopotential_rule`
(`src/madness/chem/molecule.cc`) derives `pure_ae` and the valence charges, and
`gth_potential_file` (`src/madness/chem/gth_pseudopotential.cc`) finds `gth.xml`
in the chemistry data directory, like the basis sets. See the madqc README,
"Pseudopotentials".

## Saved states in HDF5 are not available

**What is refused.** `backend hdf5` in the io block is refused for every
`--wf=scf` and `--wf=response` run, before any work:

```text
shared SCF checkpoints require native archives
```

So in this version the saved ground state and the saved response states are
always native MADNESS archives. A run cannot write them as HDF5, and a restart
cannot read HDF5. The response block's `hdf5` alias is retired (step 6.4): every
response run that set it was refused anyway, after the SCF. The other workflows
ignore the key, with a note in the log.

**Why.** A saved state is a node folder (`src/madness/chem/NodeArchive.h`):
a `description.json` and an `archive/` folder that the application fills. The
ground state (`src/madness/chem/SCFCheckpoint.cc`) and the response
(`shared_response_checkpoint.hpp`, `shared_es_checkpoint.hpp` in
`src/apps/molresponse/solvers/`) fill it with native parallel archives only;
none of them has an HDF5 path. The refusals are in
`src/apps/madqc/WorkflowDriver.hpp` (`shared SCF checkpoints require native
archives`) and, for the response, in `src/apps/molresponse/madqc_adapter.hpp`
(`shared response restart uses native checkpoints`). The older HDF5 restart code
of the response (`src/apps/molresponse/solvers/function_hdf5_io.hpp`) is still
built in HDF5 builds but no madqc run reaches it. The `pymra_hdf5` seed (the
`seed_es_from_hdf5` tool) is a seed, not a saved state, and still works.

**What to try first.** Give the node writers an HDF5 form behind one
interface, so a node's `archive/` holds either form and its `description.json`
says which. Then lift the refusal for the ground state,
check a restart from an HDF5 node against a native one, and only then do the
same for the response nodes.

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
