# The results file: `results.json`

`<run>/results.json` holds every value a person wants from a run folder, and
next to each value how well converged the states it was computed from were.
Facts about one saved state are in that state's node folder under `states/`;
time and memory are in `timings.json`. Each application replaces its own entry
when it finishes and leaves the others alone. A file of another version is
replaced, not merged.

## Top level

```json
{
  "version": 9,
  "provenance": {
    "code_version": "<git commit the program was built from>",
    "launched_at": "2026-11-25T09:12:03.512Z",
    "mpi_processes": 1,
    "threads_per_process": 16,
    "archive_io": "native",
    "pseudopotential_file": "/path/to/src/madness/chem/gth.xml",
    "pseudopotential_functional": "LDA"
  },
  "calculations": [ <entry>, ... ]
}
```

`provenance` describes the launch that wrote the file last. `code_version` is
recorded when the program is built, so it names the commit of the last build
(`git rev-parse HEAD` then), with `-dirty` appended when tracked files had
uncommitted changes.
`threads_per_process` counts the pool threads and the main thread, as
`timings.json` does. `archive_io` is `native`: saved states are native MADNESS
archives, and HDF5 is not available
([`madqc/HDF5_IO.md`](../../../madqc/HDF5_IO.md)).
`pseudopotential_file` and `pseudopotential_functional` are present only when
the ground state used GTH pseudopotentials: the data file read (its resolved
path) and the functional the file says it was fitted for (the `functional`
attribute of its `<name>` element), or `not recorded` when the file does not
say. Version 7 added these two keys. Version 8 added the ground-state property
`geometry_optimization` and the seed kind `previous_geometry`. Version 9 added
`continued_from_step` in `geometry_optimization` and the response entry's
`geometry` (both at an optimized geometry).

## One entry

```json
{
  "calculation_id": "response",
  "application": "molresponse",
  "protocol": {"threshold": 0.0001, "k": 6},
  "targets": {
    "driven_states": {"bsh_residual": 0.01, "density_change": 0.01},
    "excited_states": {"bsh_residual": 0.05, "density_change": 0.05, "energy_change": 0.05}
  },
  "properties": { "<name>": <property>, ... },
  "run": {"stop_reason": "complete", "dropped_work": [], "unconverged": []},
  "state_metrics": {
    "dipole_z-f0.00000": {
      "protocol": {"threshold": 0.0001, "k": 6},
      "updates": 7,
      "status": "complete",
      "subjects": {"response": {"values": {"bsh_residual": 2.3e-06, "density_change": 3.4e-05}, "availability": {}}}
    }
  }
}
```

- `calculation_id` is `ground_state` (written by `moldft`) or `response`.
- `protocol` is the final level of the request.
- `targets` is the final-level target of each metric, as the convergence
  decision module resolved it for the application. When the response entry
  solves driven and excited states with different targets, each kind is named
  (`driven_states`, `excited_states`); otherwise `targets` is one object of
  metric to target. Every target is met when the value is at most the target.
  A driven state's `bsh_residual` is relative to the size of the response: the
  combined residual of its functions over their combined norm (the combined
  residual alone for a state with no response, whose combined norm is below
  the level's threshold); its `density_change` is absolute. An unwritten driven-state target is 100 × the finest threshold at the
  final level (5 × max(threshold, 100 × the finest threshold) for excited
  states), so the single-level example here shows 1e-2 and 5e-2. Targets are written
  to three significant figures.
- `convergence` appears on the entry instead of on its properties when every
  value of the entry comes from the same state: the `ground_state` entry has
  one `convergence`, the worst measured values of its saved state, and its
  properties have none.
- `run` appears only on the response entry. `dropped_work` and `unconverged`
  are always lists, empty when there is nothing to list. `unconverged` names,
  by folder, each state that ended without meeting the request.
  `dropped_work` lists planned second-order work that was never delivered,
  each `{id, top_protocol_key, reason}`; the reason says whether the work was
  out of scope for this ground state (`out of scope: …`), gated out because
  its prerequisites never converged, or (for two-photon legs) waited on an
  excited-state set that never converged. `stop_reason` is `complete` only
  when both lists are empty; it is `unconverged` when only `unconverged` is not
  empty, and `complete_with_dropped_beta` when work was dropped, which takes
  precedence.
- `state_metrics` is keyed by node name: the per-state table behind every
  `convergence`. Each node gives the level it was saved at, the number of
  updates it took at that level (`updates`, the node description's
  `updates_at_protocol`; one number for an excited-state set, whose roots are
  updated together), and the measured values of each of its subjects. A driven
  state has one subject (`response`), an excited-state set one per root
  (`es_root_0000`, …), the ground state one (`ground`). A second-order source
  is built rather than iterated, so it has no `updates` and its `subjects` is
  empty. A state reused from an earlier launch keeps the count it was saved
  with. `status` is `complete` when the state's stored metrics meet the
  current request at its final level (the test a restart makes to reuse the
  state), otherwise `unconverged`. It is decided when the file is written and
  stored nowhere else; a second-order source listed here is always `complete`.
  The occupied source of a frozen-virtuals ground state was solved under
  another request, so its entry has no `status`.
- `citations` appears on the `ground_state` entry: which external libraries
  the ground state used (`dftd3`, `libxc`, `pcm`, each true or false). `madqc`
  prints the matching citations at the end of the log from it.
- **A failed calculation.** When this folder's calculation ends in an error,
  its entry is written with `"status": "failed"` and `"error": {"task_index":
  <i>, "message": "<text>"}`, replacing any entry an earlier launch left under the
  same id. Such an entry has no properties; `summary.txt` opens with it in its
  `NOT COMPLETE` block.
- **A refused launch** asks for another calculation than the one the folder
  holds (for example the ground-state model differs from the saved state, or
  a requested response state conflicts with the one saved for it). It stops
  before any solve with a message in the log and a non-zero exit, and writes
  nothing into the run folder: `results.json`, `summary.txt`, `timings.json`
  and the saved states stay as the earlier launches left them. In a response
  launch the reused ground state's entry, its timings and the states' launch
  rows in `history.jsonl` are therefore written only once every response
  state has been planned.

## One property

A property with one answer has `value` (on the `ground_state` entry the
`convergence` is the entry's, so the property has none):

```json
"total_energy": {
  "units": "hartree",
  "value_type": "real",
  "value": -1.1335935503913517,
  "status": "complete"
}
```

A property with several answers (one per frequency, frequency pair or root) has
a `values` list. Each item has the keys that say what it belongs to, then
`value` or `components`, then `status` and `convergence`:

```json
"polarizability": {
  "units": "bohr^3",
  "value_type": "real",
  "values": [
    {"frequency": 0.0,
     "components": {"zz": 6.4364},
     "status": "complete",
     "convergence": {"bsh_residual": 2.25e-06, "density_change": 3.42e-05}}
  ]
}
```

The excited states are one property, `excited_states`, with one item per
root. Each value of a root is its own key, so `units` maps each to its unit:

```json
"excited_states": {
  "value_type": "real",
  "units": {"excitation_energy": "hartree", "oscillator_strength": "dimensionless",
            "transition_dipole": "atomic_units", "transition_quadrupole": "atomic_units"},
  "definitions": {"transition_quadrupole": "nontraceless second moment"},
  "values": [
    {"root": "es_root_0000",
     "excitation_energy": 0.46583,
     "oscillator_strength": 0.28548,
     "transition_dipole": {"x": 0.0, "y": 0.0, "z": -0.95878},
     "transition_quadrupole": {"xx": 0.0, "xy": 0.0, ...},
     "status": "complete",
     "convergence": {"bsh_residual": 3.85e-05, "density_change": 0.000109, "energy_change": 1e-07}}
  ]
}
```

A root value that was not computed is absent from its item and named in
`availability`; the item is then `partial`, or `unavailable` when nothing was
computed.

When the set started from a seed (`seeds/`, e.g. imported from DALTON), each
item also has `seed_match`: the seed guard, saved with the roots in the set's
node (`details.seed_guard`). It is absent when the set did not start from a
seed, and it describes the roots as saved: a later save of the set (a
continued solve) drops it.

```json
"seed_match": {"seed_slot": 0, "omega_seed": 0.32186, "omega_shift": -4.8e-05,
               "seed_overlap": 0.99877, "best_seed_slot": 0, "best_overlap": 0.99877}
```

`seed_overlap` is the root's overlap with the seed root of the same identity
(`seed_slot`), `best_overlap` its largest overlap with any seed root
(`best_seed_slot`), both normalized in the response metric (⟨X|X'⟩, minus
⟨Y|Y'⟩ for the full model). `omega_shift` is `excitation_energy` −
`omega_seed`. A `best_overlap` below 0.5 means the root left the state the seed
described. The property's `units` and `definitions` carry a `seed_match` entry.

- A property holds the value at the final protocol level only. Earlier levels
  are in the node histories and the log.
- `status` (`complete`, `partial` or `unavailable`) is on every property or
  item, decided when the file is written. An `unavailable` value has no
  `value`; its components, if any, are empty. `status` is the verdict.
- `availability` appears only when something is missing: it lists each missing
  component (or `value`) with the reason, which names the state that fell short
  by its folder name.
- `convergence` is the worst measured value of every metric that has a
  target in the entry's `targets` (`bsh_residual`, `density_change`), and of
  `energy_change` whether targeted or not (the ground state has an energy
  target only when the input writes `convergence.energy_change`), over every state the value was computed from, at the final level,
  taken from `state_metrics`, written to three significant figures
  (`state_metrics` and every property value keep full precision). For a value
  of an excited root, that root's own metrics count. **It is a measurement of
  the states, not an error bar on the property.** A metric no state measured is
  left out (a driven state has no `energy_change`), so a value whose states
  were never saved has an empty `convergence`.
- A property that was not requested is absent, not `unavailable`.

Which states a value used follows from what it is:

| Property | Item per | Identifying keys | States its convergence covers |
|---|---|---|---|
| `total_energy`, `orbital_energies`, `energy_components`, `dispersion_energy`, `dipole`, `gradient`, `populations` | (one value) | | the ground state (written once, on the entry) |
| `geometry_optimization` | geometry solved | `geometry` | the ground state at the final geometry (the entry's); each item's energy is that geometry's, whose state the next geometry replaced |
| `polarizability` | frequency | `frequency` | the dipole states at that frequency |
| `hyperpolarizability` | frequency pair | `frequency_b`, `frequency_c` | for each component ABC: the A state at ω_B + ω_C, the B and C states, and the second-order source |
| `polarizability_gradient` | laser frequency | `frequency` | as β; components are keyed by nuclear coordinate, then dipole pair |
| `excited_states` | root | `root` | the root; the item holds `excitation_energy`, `oscillator_strength`, `transition_dipole`, `transition_quadrupole`, and `seed_match` for a seeded set |
| `two_photon_absorption` | root | `root`, `energy`, `frequency` | the root and the three dipole states at `frequency` (half the root's energy) |
| `vibrational_analysis` | (one value) | | the static nuclear-displacement states; `value` holds `hessian`, `frequencies`, `normal_modes`, `reduced_mass` |
| `raman_spectrum` | laser frequency | `frequency` | the Hessian's states and that frequency's polarizability-gradient states; `value` is the list of mode rows |

A geometry optimization (`madqc --optimize --wf=scf`) writes the ground-state
entry of its final geometry, with the `gradient` there, and one more property,
`geometry_optimization`. Its `values` hold one item per geometry the ground
state was solved at, in order: `geometry` (from 1), `step` (the optimizer
iteration, from 0, at a geometry where the optimizer took the gradient; absent
for a line-search point, which needs only the energy), `energy`, `max_gradient`
(the largest component of the gradient the optimizer tests, with translations
and rotations projected out; present with `step`) and `updates` (the
ground-state updates that geometry used, 0 for a reused saved state). Beside
them: `followed` (`ground_state`: the energy and gradient the optimization
followed), `converged`, `steps` (the optimizer's step count), `final_energy`,
`max_gradient` (at the last step), `final_geometry` (bohr, in the molecule's
JSON form), and `criteria`: for each of `energy_change`, `max_step` and
`max_gradient` its `target`, the value `reached` at the last step (the change
from the step before; absent at the first step, where the optimizer does not
test it) and whether it was `met`. The optimizer also stops when the gradient
is below its assumed precision (`gradient_precision`); `converged_by` says
which rule stopped it (`criteria` or `gradient_precision`). An optimization that
reached `maxiter` (also given) without converging is `partial`, with the reason
under `availability.converged`, and `summary.txt` lists it under `NOT
COMPLETE`.

```json
"geometry_optimization": {
  "value_type": "real",
  "units": {"energy": "hartree", "max_gradient": "hartree/bohr", "final_geometry": "bohr"},
  "followed": "ground_state",
  "converged": true,
  "converged_by": "gradient_precision",
  "steps": 1,
  "criteria": {"energy_change": {"target": 2e-06, "reached": 8.71e-06, "met": false},
               "max_step": {"target": 0.001, "reached": 0.00823, "met": false},
               "max_gradient": {"target": 0.0001, "reached": 2.67e-06, "met": true}},
  "gradient_precision": 1e-05,
  "maxiter": 10,
  "final_energy": -7.98736310,
  "max_gradient": 2.67e-06,
  "final_geometry": {"symbols": ["Li", "H"], "geometry": [[0.0, 0.0, 0.75427], [0.0, 0.0, -2.27927]], ...},
  "values": [
    {"geometry": 1, "step": 0, "energy": -7.98735438, "max_gradient": 0.00103, "updates": 8, "status": "complete"},
    {"geometry": 2, "energy": -7.98735828, "updates": 8, "status": "complete"},
    {"geometry": 3, "step": 1, "energy": -7.98736310, "max_gradient": 2.67e-06, "updates": 8, "status": "complete"}
  ],
  "status": "complete"
}
```

The entry's `start` is that of the final geometry: `{"from": "seed", "seed":
{"kind": "previous_geometry", "folder": "states/ground_state", "geometry": n}}`
from the second geometry on, where `n` is the geometry the orbitals were solved
at (they are re-expanded in the minimal AO basis on the moved atoms).

**A restart of an optimization.** The same input, launched again with
`--optimize` in the same folder, continues the saved optimization (the madqc
README says when). The file then describes that launch: its entry's `start` is
`{"from": "restart", "state_started_from": "seed", "seed": {...}}` when the
saved state was reused or continued, and `values` lists only the geometries
this launch evaluated, from the one it continued at. That first item carries
`continued_from_step`, the optimizer step it continued as. The earlier
geometries are not listed: they are not kept anywhere once their states have
been replaced. `geometry` keeps counting over the whole optimization, and
`steps` is the optimizer's step count over the whole optimization. `criteria`
are tested against the step before, which the saved state keeps, so a finished
optimization launched again reports what it reported before:

```json
"values": [
  {"geometry": 3, "step": 1, "energy": -7.98736310, "max_gradient": 2.67e-06, "updates": 0,
   "status": "complete", "continued_from_step": 1}
]
```

**Properties at an optimized geometry.** A response launch with `--optimize`
(`--wf=response`) computes its properties at the ground state's final geometry.
Its entry then names that geometry under `geometry` (bohr), the same as the
ground state's `final_geometry`:

```json
"geometry": {"symbols": ["Li", "H"], "geometry": [[0.0, 0.0, 0.75427], [0.0, 0.0, -2.27927]],
             "units": "bohr", "from": "geometry_optimization", "optimization_geometry": 3}
```

`optimization_geometry` is the geometry's number in the optimization. Without
`--optimize` the response entry has no `geometry`: its properties are at the
input geometry.

The ground entry's `orbital_energies` also says which energies are occupied,
`"occupied": {"alpha": n}` (and `beta` when there are beta energies), and
whether the orbitals are `"canonical"` or `"localized"` (`orbitals`). With
localized orbitals the energies are diagonal Fock elements, not eigenvalues.

The ground entry's `energy_components` holds the final `kinetic`,
`nuclear_attraction`, `coulomb`, `exchange_correlation` and
`nuclear_repulsion` terms, and `pcm` when PCM is on. `dispersion_energy` is
present when a dispersion correction is on, `populations` when a population
analysis was requested, `dipole` and `gradient` when computed.

## Derived quantities

The numbers people quote are written beside the tensor or value they come
from. An item (or a single-answer property) gains a `derived` object; its
property gains `definitions`, the formula of each derived quantity in plain
text, and `derived_units`, the unit of each:

```json
"polarizability": {
  "units": "bohr^3",
  "definitions": {"isotropic": "(xx + yy + zz) / 3", "anisotropy": "sqrt( 1/2 [ ... ] )"},
  "derived_units": {"isotropic": "bohr^3", "anisotropy": "bohr^3"},
  "values": [
    {"frequency": 0.0,
     "components": {"xx": 5.1, "xy": 0.0, ...},
     "derived": {"isotropic": 5.55, "anisotropy": 1.34},
     "status": "complete",
     "convergence": {...}}
  ]
}
```

- A derived quantity is written only when the item is `complete` and every
  component it needs is present. Otherwise it is absent; nothing is summed
  over part of a tensor. `definitions` and `derived_units` name only the
  quantities that appear.
- Derived quantities follow the tensor's convention: no convention factor is
  applied.
- The formulas are in `src/madness/chem/DerivedQuantities.h` and unit-tested
  there; `src/madness/chem/DerivedResults.h` writes them into the file. They
  are computed afresh every time `results.json` is written, from the values
  in it, so they cannot disagree with it.

| Property | `derived` | Needs |
|---|---|---|
| `orbital_energies` | `homo_energy`: the highest occupied orbital energy; `{"alpha": …, "beta": …}` when there are beta energies | the energies and `occupied`; absent for localized orbitals unless each spin has at most one occupied orbital |
| `dipole` | `dipole_magnitude` (atomic units), `dipole_magnitude_debye` | the dipole |
| `polarizability` | `isotropic` = (xx + yy + zz)/3; `anisotropy` = sqrt(½[(xx−yy)² + (yy−zz)² + (zz−xx)²] + 3[xy² + xz² + yz²]) | the diagonal; for `anisotropy` also each off-diagonal pair, which enters as the mean of ij and ji when both are present |
| `hyperpolarizability` | `vector` {x, y, z}, β_i = ⅓ Σ_j (β_ijj + β_jij + β_jji); `vector_magnitude`; `parallel` = ⅗ Σ_i β_i μ_i / \|μ\|; `hrs` = sqrt(⟨β_ZZZ²⟩ + ⟨β_ZXX²⟩); `hrs_depolarization` = ⟨β_ZZZ²⟩/⟨β_ZXX²⟩ | all 27 components; `parallel` also the ground entry's dipole, and is absent when it was not computed or \|μ\| < 1e-8; `hrs_depolarization` is absent when `hrs` < 1e-8 (a noise-level tensor) |
| `excited_states` | `energy_ev` (× 27.211386245981, CODATA), `wavelength_nm` = 10⁷ / (E × 219474.63136314) | the excitation energy |
| `two_photon_absorption` | `Df`, `Dg`, `D_linear`, `D_circular`, `R`, `sigma_linear_gm`, `sigma_circular_gm` | computed by the two-photon assembly from the root's S and energy |

β_ijk is the component named `ijk`. The hyper-Rayleigh averages are those of
Bersohn, Pao and Frisch (1966) with no Kleinman symmetry assumed: the squares
of the laboratory components β_ZZZ and β_ZXX averaged over all orientations,
evaluated exactly.

The two-photon cross section is σ = N π² α a0⁵ ω² D g / c in GM (1 GM =
1e-50 cm⁴ s per photon) with N = 8 (prefactor 8π²), ω = E/2 the photon energy,
and lineshape g = 1/Γ at resonance, a constant rather than a normalized
Lorentzian, with linewidth Γ = 0.1 eV taken as a full width at half maximum.
This is DALTON's AU_TO_GM. The two-photon `definitions` state it, so a reader
can convert to another convention; `units` holds only the tensor's and the
energy's units.

`raman_spectrum` keeps its per-mode quantities in each mode row of `value`
(`activity_au`, `dep_ratio`, `pol_int`, …), beside the mode they belong to;
its `definitions` name the formula of each.

## A state name is its folder name

Every key of `state_metrics`, and every name in an `availability` reason, is a
node folder name:

| Name | Folder |
|---|---|
| `ground_state` | `states/ground_state/` |
| `dipole_z-f0.00000` | `states/response/dipole_z-f0.00000/` |
| `excited-full` | `states/response/excited-full/` |
| `<vbc name>` | `states/response/<vbc name>/` |

## The text summary: `summary.txt`

`<run>/summary.txt` is `results.json` formatted for people. It is written from
the parsed `results.json` alone, every time `results.json` is written, so the
two never disagree; nothing reads it back. `madqc` prints the same text last in
the log when the run's `verbosity` (`io` block) is `progress` or more; the file
is written at every level.

- Tables carry values and convergence only, no status column. A missing value
  prints as `-`; an item that has no value still shows each requested component.
- Convergence values and targets are in scientific notation to three
  significant figures. A value above its target is marked `*`; a value
  with no target (an unwritten ground-state energy change) is never marked; one note at the
  end of the section reads `* above target: the state stopped without meeting it`
  (every rule is value <= target, so a value above its target belongs to a state
  that stopped at its iteration limit).
- Values in hartree are printed to 8 decimals, response property values to 6
  decimals, other values to 6 significant figures, response frequencies to 5
  decimals as in the state folder names. A value below 1e-10 in magnitude
  prints as `0`.
- Energy components print in the order kinetic, nuclear attraction, Coulomb,
  exchange-correlation, nuclear repulsion.
- If any property or item is not `complete`, or the run stopped for another
  reason, dropped work, or a calculation failed, the file opens with a
  `NOT COMPLETE` block: one line per item with its reason from `availability`.
- The response section ends with the run line: the stop reason, with the
  number of unconverged states when there are any, then the dropped count,
  e.g. `run: unconverged (2 states). Nothing dropped.`
- `madqc` prints each task's wall time and the citations of external modules
  after the summary in the log (and appends them to `<prefix>.out`). The wall
  time is not in `results.json`; the citations come from the ground state's
  `citations`. Neither is in `summary.txt`.
- The Hessian, normal modes, transition quadrupoles, polarizability-gradient
  components and anything else too large for a table are named on one
  `not printed (see results.json)` line.
- A geometry optimization prints a block under the ground state: its steps,
  whether it converged (and by which rule), the final energy, the largest
  gradient, a table of the three criteria at the last step, and one row per
  geometry solved (`geometry`, `step`, `energy`, `max_gradient`, `updates`). The
  final geometry is named on the `not printed` line. A launch that continued a
  saved optimization prints `continued from step k (geometry n); earlier
  geometries are not listed` above its rows.
- An excited-state set that started from a seed has one more column,
  `seed overlap` (`seed_match.seed_overlap`).
- Derived quantities print under their table, one line each: in the table as
  extra rows of the item (polarizability, hyperpolarizability, two-photon), or
  as lines under it (excited states, orbital energies, dipole). A unit is
  printed after the value when it is not the table's own unit. A
  hyperpolarizability whose 27 components are too many for the page prints
  its derived quantities only. For two-photon absorption only `D_linear` and
  `sigma_linear_gm` are printed; the circular values stay in `results.json`.

The summary of an H2 run (RPA, the lowest excited state, static α_zz):

```text
madqc summary
  code      ad5db99a6-dirty
  launched  2026-11-26 12:30 UTC
  run       1 process x 16 threads

Ground state (moldft, hf), level 1.0e-04 k 6
  reached   bsh_residual 2.16e-05   density_change 2.79e-05   energy_change 2.73e-08
  targets   bsh_residual 5.00e-04   density_change 5.00e-04

  property      value        units
  total_energy  -1.13359355  hartree

  energy_components (hartree)
  term                  value
  kinetic               1.12695922
  nuclear_attraction    -3.63456716
  coulomb               1.31782227
  exchange_correlation  -0.65891220
  nuclear_repulsion     0.71510434

  orbital_energies (hartree)
  spin   orbital  value
  alpha  0        -0.59489421
  homo_energy  -0.59489421

Response (molresponse), level 1.0e-04 k 6
  targets   driven:  bsh_residual 1.00e-02   density_change 1.00e-02
            excited: bsh_residual 5.00e-02   density_change 5.00e-02   energy_change 5.00e-02

  excited states (energy in hartree)
  root          energy      osc. strength  bsh_residual  density_change  energy_change
  es_root_0000  0.46583341  0.285480       3.85e-05      1.09e-04        1.00e-07
  es_root_0000  energy_ev      12.675973 eV
  es_root_0000  wavelength_nm  97.810400 nm

  transition dipole (atomic_units)
  root          x  y  z
  es_root_0000  0  0  -0.958778

  polarizability (bohr^3)
  frequency  component  value     bsh_residual  density_change
  0.00000    zz         6.436397  2.25e-06      3.42e-05

  not printed (see results.json): transition_quadrupole

  run: complete. Nothing dropped.
```
