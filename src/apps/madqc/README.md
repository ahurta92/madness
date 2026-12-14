# MADQC — Multiresolution Quantum Chemistry

`madqc` is the public executable for the supported chemistry engines. It reads
one input file plus command-line overrides, builds a workflow, and calls the
numerical applications. Dependencies between applications belong to workflow
code. Dependencies between response states and properties belong to molresponse.

There is no named-stage input language or separate `moldft`, `nemo`,
`molresponse`, `cis`, `oep` or `cc2` executable. Engines not represented by madqc
retain their separate builds; see the [application inventory](../README.md).

## Running a calculation

```sh
madqc --wf=scf h2o.in
madqc --wf=response he.in
madqc --help=response
madqc --print_parameters=dft
```

Prefer the tested decks in [src/examples/qc](../../examples/qc/README.md).
`--workflow`, `--wf` and `--w` select the same workflows, in that precedence
order. Supported workflows are `scf`, `nemo`, `response`, `cis`, `oep`, `mp2` and
`cc2`; the last two require a GENTENSOR build. `--optimize` applies to `scf`,
`response` (the ground state is optimized, then the response runs at the final
geometry) and `nemo`.

**Geometry optimization of the ground state** (`--optimize --wf=scf`) runs in
the shared run folder, like `--wf=scf`. Every geometry runs the ground state in
`states/ground_state/`. The first starts as a plain `--wf=scf` run does (its
saved state, a named seed, or the guess). Each later geometry starts from the
previous geometry's orbitals, re-expanded in the minimal AO basis on the moved
atoms, at the first protocol level (as upstream MADNESS does); its `start` in
`results.json` reads `{"from": "seed", "seed": {"kind": "previous_geometry",
...}}`. Each geometry's save replaces the last, so the finished folder is the
point of the final geometry. The run reports in `results.json`: the ground-state
entry at the final geometry, with its gradient, and one property,
`geometry_optimization` (one item per geometry solved, the final geometry, and
whether the optimization converged against which criteria; see
`src/apps/molresponse/docs/guides/results_file.md`). It writes no
`calc_info.json`. `--optimize --wf=nemo` keeps its own layout (`task_0/`,
`calc_info.json`).

**An optimization is identified by its input**: this starting geometry, this
model, optimized. You never copy the final geometry into a new input. Launch the
same input again, with `--optimize`, in the same folder, and it is a restart of
that optimization:

- **Finished:** the orbitals load at the saved geometry, the energy and gradient
  are evaluated there once, and the optimizer judges. When its criteria are met
  nothing else runs (no ground-state update when the saved state meets the
  request).
- **Criteria tightened** (the `optimization` group, or the `dft` convergence
  targets): the same start, and the optimizer continues from the saved geometry
  until the new criteria are met.
- **Interrupted** (for example by `maxiter`, or a killed job): it continues from
  the last saved geometry, not from the input's.

**To compute properties at the optimized geometry, launch the same input again
with the property block**, as `--optimize --wf=response`. The ground state
restarts as above, and the response runs at the optimized geometry. Its entry in
`results.json` names that geometry (`geometry`). The same launch in a new
folder optimizes first and then computes the properties.

The ground state keeps where the optimization stands in its node record
(`details.optimization` in `states/ground_state/archive/record.cbor`; shown by
`madqc --states=<run folder>`): the input
geometry it started from, the number of geometries solved, the optimizer step a
continuation starts at, and the step before it (energy, coordinates and
gradient), so the first evaluation of a restart is judged exactly as it was
when the optimization stopped. It keeps no "converged" flag. The approximate
Hessian is not kept: a continuation starts it again from the diagonal guess,
with the one update its last step makes. That can cost an extra step, never a
different answer. `results.json` lists only the geometries of the launch that
wrote it; the first says from which step it continued (`continued_from_step`).

Refused, writing nothing: a launch without `--optimize` in a folder that holds
an optimization (the message says to add `--optimize`); an optimization whose
starting geometry or model is not the folder's (use a new output prefix); a new
optimization in a folder that holds saved states of other kinds
(`states/response/`, `states/virtuals/`), which belong to the input geometry.
Response states made at the optimized geometry are kept by a restart, and are
used as usual. The optimizer stops before it moves the geometry away from saved
response states, which it does not carry forward.

**Pseudopotentials run for the ground state only** (`--wf=scf`, see below);
every other workflow on them is refused at input time. This, and a shutdown hang
at `MAD_NUM_THREADS=0`, are described in [KNOWN_ISSUES.md](KNOWN_ISSUES.md).

### Pseudopotentials

GTH pseudopotentials are asked for in the molecule block, in one of two ways:

- `psp_calc true`: every atom is a pseudo-atom;
- an atom written `ps<symbol>`, for example `psNe 0 0 0`: that atom only; the
  others stay all-electron.

When the molecule holds a pseudo-atom, `pure_ae` is set false (do not write
it; `pure_ae true` together with a pseudo-atom is an input error that names
the atom), and each pseudo-atom carries its valence charge Zeff from the GTH
data, so a GTH neon treats 8 electrons, not 10. A molecule without pseudo-atoms
is read exactly as before.

The GTH data come from one of two files in the chemistry data directory
(`src/madness/chem`, installed beside the basis sets): `gth_pbe.xml` when the
dft block's `xc` names PBE, `gth.xml` (fitted for LDA) otherwise. `psp_file` in
the molecule block names another file. A file is looked for as given (so a
relative name is first tried in the working directory), then in the directory
in the environment variable `MRA_CHEMDATA_DIR`, then in the one compiled in.
The run prints the file it read and the functional the file says it was fitted
for, and warns once when that is not the run's `xc` (or when the file does not
say); `results.json` records both under `provenance`.

Only the ground state, `madqc --wf=scf`, runs with pseudopotentials. `--wf=response`,
`nemo`, `cis`, `cc2`, `mp2`, `oep` and `--optimize` on a pseudopotential ground
state have never been run and are not supported: madqc refuses them at input
time, before any run folder is created. The population analysis (`population`
in the dft block) needs an all-electron calculation and refuses
pseudopotentials too.

Input supports plain parameter blocks and JSON. Command-line group overrides,
for example `--dft="maxiter=30;convergence.energy_change=1e-6"`, take precedence
over the file. `--geometry=he`, XYZ geometry files, `--prefix=RunName`, help,
parameter listing and inspection remain available. Invalid named blocks or
retired selectors fail before calculations create output.

## SCF convergence and restart

The SCF application owns its functions, history and KAIN update. It evaluates
the functions it will save, then passes measurements to the shared controller.
For example:

```text
dft
    xc hf
    protocol [1e-4, 1e-6]
    maxiter 30
    convergence.bsh_residual 5e-4
    convergence.density_change 1e-4
    convergence.energy_change 1e-6
end
```

Tolerances are explicit metric requests, not aliases for the retired SCF
`dconv`/`econv` inputs. A written target is judged as written: at an
intermediate protocol level it is raised to the floor (`floor_factor` times the
level's threshold), and at the final level it is kept, with a warning when it
is below the floor. Writing a target makes that metric a criterion.

With no target written, the SCF follows the old rule at every level, the final
one included: with `tau` the level's threshold and `D = max(tau, 1e-4)`, the BSH
residual must fall below `5 * D` and each spin-density change below
`max(5, natom) * D`. A single coarse level `[1e-3]` thus converges at `5e-3`,
and `[1e-4, 1e-6]` at `5e-4` on both levels. Energy and kinetic change are
measured and reported but are criteria only when written. These are interim
defaults that reproduce the old behaviour; measured defaults are a separate,
later decision. Protocol changes carry orbitals forward, rebuild the
operators and reset KAIN and comparison history. Missing history is reported
as unavailable, never as a zero change. The final requested representation must
be reached even if an earlier protocol meets the requested tolerances.

`restart auto` reuses a usable saved state whose measured metrics satisfy the
request; otherwise it continues from it with fresh checks. Each restart receives a
fresh `maxiter` update allowance. `--continue` additionally requires an existing
saved ground state. `restart none` sets the saved state aside (the next save
replaces it). `restart read_only` and `--restart_info=<run-directory>` are for
inspection and plotting.
Checkpoint saves default to endpoints; `checkpoint.every_iterations N` enables
additional saves. Selected-checkpoint damage is an error, not a silent fallback
to an analysis file. Shared restart archives use the native format.

The response workflow first obtains a qualified SCF checkpoint. The response
engine loads that exact source.

## Restart, seed, guess

Three kinds of starting functions, and the words are kept apart:

- **Saved state**: functions this run solved and saved in a node folder under
  `<run>/states/`. Starting from one is a **restart**.
- **Seed**: functions that come from somewhere else: a Dalton calculation, an
  NWChem calculation, or a MADNESS restart file of another run. A seed is used
  only when the input names it with `seed`.
- **Guess**: the starting functions MADNESS builds itself when it has neither
  (for the ground state, the atomic guess).

A ground state starts from the first of these that applies:

1. its saved state in `states/ground_state/`, unless the dft block says `restart none`;
2. the seed the dft block names with `seed`;
3. the guess.

Nothing else is read. A loose `<prefix>.restartdata` or `<prefix>.restartaodata`
in the run folder is not read; when one is there the log says it was ignored and
how to name it. With `restart none` the log says the saved state is set aside.

| dft block key | Values | Meaning |
|---|---|---|
| `restart` | `auto` (default), `none`, `read_only` | what to do with the saved state: use it, set it aside, or use it without iterating (an error if there is none). `iterate`, `ao` and `nwchem` are retired and name their replacement. |
| `seed` | `none` (default), `dalton`, `nwchem`, `file` | the seed to start from when there is no saved state (or with `restart none`) |
| `seed_file` | a path | with `seed file`: a MADNESS restart file of another run, `<name>.restartdata` (orbitals, geometry checked) or `<name>.restartaodata` (AO projections) |
| `nwfile` | a base name | with `seed nwchem`: the NWChem `.out`/`.movecs` files |

The Dalton directory is `io.dalton.dir` (the response block's `dalton.dir` is an
alias). A seed needs its location key, and a location key needs the `seed` that
names it: `dalton.dir` without any `seed dalton`, `nwfile` without `seed nwchem`,
or `seed_file` without `seed file` is an input error. A seed made for another
geometry is an error.

A Dalton seed is converted once into `<run>/seeds/ground_state/` (a node of kind
`seed`, whose lineage names the Dalton directory and the geometry check); a rerun
that needs the seed again reuses it, and a seed from another source is replaced,
with a message. A `seed file` is read where it is, not copied. An NWChem seed is
converted from its files at every start from it. The saved ground state records
in its lineage what it started from: `{"start": "seed", ...}` with the seed's
source, or `{"start": "guess"}`; a restart keeps the lineage of the state it
continues. `results.json` reports it in the ground-state entry as `start`:
`{"from": "seed", "seed": {"kind": "dalton", "folder": "seeds/ground_state"}}`,
`{"from": "guess"}`, or `{"from": "restart", "state_started_from": ...}` (with the
seed's kind when the saved state started from one), and the summary prints it on
a `start` line under the ground state's title.

A response state (a frequency state or an excited set) whose own saved state met
the request when the launch began is reused: nothing is solved, and the log
prints its saved metrics against the current targets with the line `Reusing saved
functions; no solver iterations required.`, as the ground state does. Its entry
in the response's `state_metrics` has `"reused": true` (false for a state solved
or continued in this launch), and the summary lists the reused states on a
`reused` line under the response's title.

The response block has its own `seed`, which names a source: `none` (default),
`dalton` or `pymra_hdf5`. A response state starts from its own saved state, the
nearest saved frequency, a seed in `seeds/response/` whose source the response
`seed` names, the guess, in that order. Each seed in `seeds/response/` records
its source in its lineage (`kind`); one whose source is not named is ignored, with
one line:

```text
Ignored: seeds/response/excited-full is a seed from dalton; to start from it, set `seed dalton` in the response block
```

| Response `seed` | Seeds it uses | Written by | Location key |
|---|---|---|---|
| `dalton` | lineage `kind: dalton` | madqc's import from `dalton.dir`, which runs for the states with no seed; or the `seed_from_dalton` tool | `dalton.dir` (required) |
| `pymra_hdf5` | lineage `kind: pymra_hdf5` | the `seed_es_from_hdf5` tool (HDF5 builds) | none: the tool writes into the run folder |

With `seed dalton`, madqc's import leaves a matching Dalton seed as it is (so a
`seed_from_dalton` seed is used as the tool wrote it) and replaces a seed from
another source.

```text
dft
    seed      dalton
end
io
    dalton.dir  dalton
end
response
    seed      dalton
end
```

## The response's own protocol

The response climbs the dft block's `protocol` list unless the response block
writes its own. A response that starts from a good seed often does not need the
coarse levels; the response block can then start at a finer one, while the
ground state still climbs its whole list:

```text
dft
    protocol  [1e-4, 1e-6]
end
response
    protocol  [1e-6]
end
```

The response list must be nonempty, every level must be a level of the dft
list, in its order without repeats, and its last level must be the dft list's
last (one calculation has one final accuracy). Anything else is an input error
that names the level. madqc never chooses a response list by itself. The ground
state finishes its list before the response starts, and the response
reprojects that final ground state at each of its own levels. How each response
state starts at its first level is unchanged: its own saved state, the nearest
saved frequency, a seed the response `seed` names, the guess. A seed is
projected at the first level of the response list.

Starting at the final level saves the coarse-level updates but puts all the work
at the expensive level, so without a good seed it is usually slower.

## Printed output and inputs

`--print_parameters=dft` and `--print_parameters=response` use aligned columns,
including long convergence names. Default and derived settings appear as
comments; explicitly supplied settings remain active input lines, so copying
the listing preserves which controls were requested. Long values remain on one
input line; their explanations continue on comment lines. Retired options are omitted from this
listing and rejected when supplied.

The response input no longer accepts named-stage accuracy/progress controls,
`stall.*`, `seed.es_warmup` or `excited.guess_max_iter`. `dconv` is also retired;
all response families use the explicit shared convergence names.

Each response solver has its own iteration settings, under the same names: the
frequency response (`freq.`, which also solves the derived legs of β, Raman and
two-photon absorption) and the excited states (`excited.`):

| setting | `freq.` default | `excited.` default |
|---|---|---|
| `maxiter`: the most iterations at each protocol level | 25 | 25 |
| `kain`: KAIN on or off | true | true |
| `maxsub`: iterates KAIN keeps | 5 | 8 |
| `maxrotn`: step restriction | 0.5 | 0.5 |
| `kain_start_residual`: KAIN only below this BSH residual | 0.1 | 0.1 after a seed or saved roots; 0 after the solver's own warm-up, unless written |

The plain `maxiter`, `kain`, `kain.min_residual` and `maxrotn` of the response
block are retired with a message naming both replacements. Also retired in step
6.4: `excited.enable` (`excited.num_states` > 0 says it; the default is 0),
`seed.freq_tol` and `seed.es_y` (now `dalton.freq_tol` and `dalton.es_y`), the
response `dalton.dir` and `hdf5` aliases (use the io block), and `beta.or`
(not implemented). What to compute is one list, `properties` (default `[]`:
polarizability, hyperpolarizability, raman; `nuclear_states` is a diagnostic
that solves the nuclear-displacement states without assembling a property, and
`raman` is what a user normally requests); the flags
`dipole`, `quadratic`, `property` and `nuclear` and the old name
`requested_properties` are retired. Raman coordinates are `raman.atoms` and
`raman.directions`; both empty (the default) is the full set with the
normal-mode analysis, and `raman.nuc_atom` / `raman.nuc_axis` are retired. The response no
longer copies the dft block's `maxiter`.

The convergence targets are shared: `convergence.bsh_residual`,
`convergence.density_change`, `convergence.kinetic_change` and
`convergence.floor_factor` apply to both solvers, and `convergence.energy_change`
to the excited states only (the frequency response cannot judge an energy
change). A solver can override any of them for itself:

```text
response
    convergence.bsh_residual    5e-4    # both solvers
    convergence.density_change  5e-4    # both solvers
    excited.convergence.density_change  1e-4    # excited states only
end
```

`freq.convergence.energy_change` is an input error. The listing shows an
unwritten target as `unset`; its help says what the solver uses then.

Keys that nothing read, or whose value had no effect, are retired and give a
message naming the replacement: in `dft`, `molecular_structure`, `smear`,
`psp_calc` and `pure_ae` (set the last two in the molecule block) and
`conv_only_dens` (in every workflow); in `response`, `prefix`,
`fock_json_file`, `archive`, `nwchem`, `nwchem_dir`, `maxsub` (the KAIN
subspace is `freq.maxsub`, default 5, for the frequency response and
`excited.maxsub`, default 8, for excited states), `engine`,
`step_restrict`, `beta.shg`, `beta.all_triplets`, `state_parallel*`,
`force_retry_removed_frequencies`, `excited.owner_group`, and `xc`, `hfexalg`,
`deriv`, `dft_deriv` and `localize` (the response always used the `dft` block's
values). `madqc --print_parameters=<group>` lists exactly the keys that work.

How much a run prints is one setting for the whole run, `verbosity` in the
`io` block; every application in the run (ground state, response, nemo, cis,
cc2, mp2, oep, the optimizer) prints at that level:

```
io
    verbosity  progress
end
```

| `verbosity` | Prints |
|---|---|
| `silent` | warnings only; no summary in the log (`summary.txt` is still written) |
| `progress` | one table per update with its step times, checkpoint and restart notices, and the summary at the end of the log |
| `breakdown` | adds the energy breakdown of each update |
| `detail` (default) | adds the SCF operation timers, the final-orbital timings and the response per-value lines |
| `debug` | adds the engines' debug output (exchange task and memory maps, solver internals) |

`print_level` is retired in madqc input, in every block: it is an input error
that names the matching `verbosity`. (Standalone programs such as `nemo` and
`cis` keep their own `print_level`.)

At `progress` the shared SCF and driven-response paths print aligned
metric tables, current limits, decisions and iteration step times. Both applications
use the same printer, with model-specific density and kinetic labels. Measured
metrics that are not selected for stopping appear as `reported only`; missing
comparison history appears as `unavailable`, never a zero change. Timings use
driver-rank elapsed seconds at existing completion boundaries; they add no
synchronization or equation evaluations. SCF reports preparation/evaluation/
decision together, checkpoint/report, and advance. Response reports evaluate,
decide, checkpoint/report, and advance. An endpoint has no advance time; a
reused checkpoint has no new iteration history; its current native load/check
interval is reported separately. These broad intervals include
associated diagnostics and are not fine-grained CPU profiles.

The final summary shows actual SCF completion and representation instead of
legacy `dconv` stamps, current calculation wall time and execution size, plus
response planning/solve/property-assembly times. It is printed at `progress`
and above and is always written to `summary.txt`.
Restart output shows saved measurements against current tolerances when they are
comparable, and states whether the functions are reused or need fresh checks. A
reuse prints only this invocation's load/check time. At `detail`, SCF also shows
final-orbital overlap, eigensolve and transformation wall intervals; these are
parts of the broad iteration interval, not additional times to sum into it.
Both SCF and response publish their measured intervals in the shared
`timings.json`, including reuse and failed invocations: one entry per launch,
identified by its start time, holding each application's steps.

The full engine output goes to stdout (your terminal or captured job log).
`<prefix>.out` receives an appended final summary; it contains the full run only
if the launcher also captures stdout there. A separate stdout/stderr job log
avoids mixing that stream with the separately written summary.

## Current run directory

For `--prefix=he-alpha --wf=response`, single-point SCF and response share:

```text
he-alpha.out                         appended human-readable summary
he-alpha/
  results.json                      requested properties and state metrics
  summary.txt                       results.json formatted for people
  timings.json                      SCF and response interval records, one entry per launch
  states.json                       every saved state and its record, for information (never read)
  analysis/
    ground_state/                   SCF diagnostics, plots and import scratch
    response/                       excited-state transition analysis (es_analysis__<protocol>.json)
  states/
    ground_state/                   the saved ground state: archive/ (functions and record.cbor), history.jsonl
    virtuals/                       frozen-occupied virtual orbitals, when requested
    response/<node>/                one folder per driven state, excited-state set or second-order source
```

There is no `he-alpha.calc_info.json`: a workflow of ground state and response
writes none, and `analysis/ground_state/` holds no `moldft.calc_info.json`.
`<prefix>.calc_info.json` is written only by a workflow that includes an
application with no `results.json` entry (nemo, cis, cc2, mp2, oep,
`--optimize --wf=nemo`); `--optimize --wf=scf` writes results.json only.
`results_json_applications()` in
`src/madness/chem/Applications.hpp` lists the applications that have one.
A run folder written before this change keeps its old `<prefix>.calc_info.json`
and `analysis/ground_state/moldft.calc_info.json`. A rerun neither updates nor
deletes them, so they can describe an older launch than `results.json`; nothing
reads them, and they can be deleted.

The same ground-state location is used by `--wf=scf`, so adding response keeps
its existing SCF work. `results.json` reflects the calculations published so
far. Restart qualification reads each node's record, inside its archive; analysis files
are diagnostics.

### What the code reads, and what is for people

**The code reads only the binary archives.** Each saved state's restart record
(its kind, protocol level, updates at that level, settings, measurements,
lineage, save time, code version and the application's facts about its
archive) is `archive/record.cbor`, a binary CBOR file written in the same save
as the functions beside it: the two are replaced together, and an interrupted
save is finished or discarded at the next launch. `states.json`,
`results.json`, `summary.txt`, `timings.json` and each state's `history.jsonl`
are for people and scripts; editing or deleting them changes no restart.

`madqc --states=<run folder>` prints every saved state under `states/` and
`seeds/` as a table (`--json` for the form of `states.json`). It reads the
archives directly and changes nothing, so it is right even after a run was
killed; a save left interrupted is marked, not finished. Each value under
"measurements" is the largest over the state's subjects (for an excited-state
set, over its roots); `E` is a saved ground state's energy. `states.json` holds
the same and is rewritten at the end of every launch that is not refused.

```text
$ madqc --states=water
Saved states in /home/me/water (read from each state's archive; nothing is changed)
state                kind          level       updates  measurements                                                       saved at
states/ground_state  ground_state  1.0e-06 k8  1        E -76.06817668  bsh 6.8e-05  dens 1.9e-04  dE 4.1e-04  dT 1.7e-03  2026-12-14T02:47:14Z
```

A run folder saved before the record moved into the archive (a
`description.json` beside `archive/`) is not read: each state is solved again
from the guess, its start line says why, and its first save replaces the old
files.
The nemo optimizer and engines awaiting adoption retain their existing workflow layout.

Previous development runs under `task_0/moldft` are rejected before writing.
A run folder written by an older version, one with a `checkpoints/` folder, is
also refused before anything is written: use a new output prefix. It is never read or
migrated.

## Output and adoption status

All supported response requests use the shared lifecycle: driven states,
coupled TDA/RPA roots, VBC and alpha/beta/Raman/2PA properties. Explicit metric
inputs customize its convergence request. For example, with the helium HF SCF input at
`protocol [1e-4]` and `k 6`:

```text
response
    dipole.directions z
    dipole.frequencies [0.05]
    freq.maxiter 30
    convergence.bsh_residual 1e-5
    convergence.density_change 1e-5
    convergence.kinetic_change 1e-5
end
```

These are test-case tolerances, not calibrated defaults. With `tau` the
level's threshold and `d = 100 *` the finest protocol threshold, an unwritten
target of a driven state (BSH residual and density change) is `d`, raised at a
level that is not the final one to the floor `5 * tau`: `[1e-4, 1e-6]` gives
`5e-4` then `1e-4`, a single `[1e-4]` gives `1e-2`, and `[1e-4, 1e-6, 1e-8]`
gives `5e-4`, `5e-6`, then `1e-6`. An excited state's unwritten target (BSH
residual, density change and excitation-energy change) keeps the old rule,
`5 * max(tau, d)` at every level (`5e-4` on both levels of `[1e-4, 1e-6]`). A written target is judged as written. Every check is `value <= T`.
These defaults are interim. Selecting kinetic change requires an explicit tolerance.
`convergence.<metric>.relative` is retired: the limit rule belongs to the solver, so
only the target is written. Full calibration is later work.
A driven state's BSH residual is relative to the size of the response: the
combined residual over all its stored functions (X and Y, before KAIN),
divided by the combined norm of those functions, each combined as the square
root of the sum of squares. A state whose combined norm is below the level's
threshold has no response to divide by; its combined residual is judged as it
is, and the log and the history mark it "no response". An excited state's
residual is the maximum over its functions. Density change uses the kernel's
induced density and is absolute. Kinetic change uses the positive,
unit-weighted sum over those functions. Energy change is inapplicable to a
driven state because its frequency is an input.

A driven state takes at most `freq.intermediate_maxiter` iterations (default
15) at a level that is not the final one, then moves on to the next level.
At the final level `freq.maxiter` (default 25) stops it with its functions
saved, and the next launch resumes it.

Restart is automatic: satisfying saved measurements are reused without another
evaluation; otherwise the saved functions resume with fresh KAIN, comparison
history and `maxiter`. Checkpoints default to endpoints, with
`checkpoint.every_iterations N` available. A capped state is saved, but its
alpha row is unavailable and the command fails; qualified independent rows remain
available. Each state keeps its own saved progress: new states start first,
unfinished states resume their saved protocol, and completed intermediate states
advance. An excited-state set asked for fewer roots than it holds uses the lowest
of them by excitation energy (of two equal energies, the one saved first), and
the log says how many are saved and how many are used. Every saved root stays in
the node: when the roots in use meet the request nothing is solved, and when
they are continued at their saved level the others are carried into each save
unchanged. A continuation that would move to another level is refused, because
it would drop the other roots. `results.json`, transition moments and two-photon
absorption report only the roots in use. Asking for more roots than saved adds
roots. Qualified final states are reused even when other states need earlier
protocols. Protocol changes convert functions and reset KAIN/comparison history.
Intermediate BSH and density limits use the legacy floor `5 * threshold`; final
limits are the requested tolerances. The scheduler uses automatic polynomial
orders. Same-model SCF refinement keeps saved response functions as guesses
with fresh checks; geometry, box, XC and localization mismatches reject. General
conversion between occupied orbital frames remains deferred. Subworlds, imported
DALTON guesses and supported open-shell HF states use the same native layer.
Independent frequencies must have distinct task identities. Refined 2PA frequencies
reuse functions only through their explicit root provenance, with fresh checks
and recorded replacement of the old task.

The `results.json` key paths of the response properties are listed in
[the example suite's README](../../examples/qc/README.md#response-cases).
Polarizability `values` is an array grouped by frequency, with `components` and
`availability` maps; each state's metrics appear once alongside these tensors.

SCF and response share the run-root records shown above. Measurements describe
the saved native functions; each property records its exact qualified sources.
An unfinished prerequisite is recorded and blocks dependent computation with a
nonzero exit status. Nemo and remaining adapters retain their existing records
(`calc_info.json`) and controls until they adopt the shared modules.
[ADOPTING.md](ADOPTING.md) is the guide to adopting them: what an application
supplies, the convergence rule, the node folder and the results file, with the
ground state as the worked example.
Existing optional HDF5 analysis/import code remains; shared HDF5 restart is a
future feature.

## Implementation and tests

- [madqc.cpp](madqc.cpp): runtime, help, inspection and exit handling.
- [WorkflowInput.h](WorkflowInput.h): collective outer-input validation.
- [WorkflowDriver.hpp](WorkflowDriver.hpp): workflow assembly and common SCF seed setup.
- [WorkflowBuilders.hpp](../../madness/chem/WorkflowBuilders.hpp): engine wiring.
- [SCFRun.cc](../../madness/chem/SCFRun.cc): shared SCF iteration/restart session.
- [madqc_adapter.hpp](../molresponse/madqc_adapter.hpp): response workflow adapter.

Build `madqc`, then run its tests with `ctest -R madness/test/madqc` and the
scientific decks with `ctest -L qctest`. Follow the repository thread-budget
instructions when running MPI or concurrent tests.
See the [workflow guide](WORKFLOWS.md) for adding an engine.
