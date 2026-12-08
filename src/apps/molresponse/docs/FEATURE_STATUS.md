# molresponse / madqc — feature status

The living status of the modern MADNESS response stack (`molresponse` solver +
`madqc` driver). This is the **user-facing** source of truth for what is ready,
what is opt-in/experimental, and what is on the roadmap. Update it as features
graduate — bump the badge, flip the default, add the guide link.

This matrix states capability and how to enable each feature; it does not report
cross-code validation numbers (those are documented separately). Per-property
detail is in the [feature guides](guides/).

**Legend**
- ✅ **Stable** — validated, on by default (or a stable opt-in flag); safe for production.
- 🟡 **Experimental / preliminary** — works, opt-in and/or interface may still change.
- 🔬 **In development** — not in this release; tracked for a follow-up.

> **The v2 engine is removed.** `molresponse` is *the* response engine (the
> `engine` key is retired: any `engine` line in an old deck fails with a migration
> hint — see `MIGRATION_FROM_V2.md`). Pre-removal v2↔v3 parity reference data is archived
> outside the release tree.

## Features

| Feature | Status | Enable | Why you'd use it | Guide |
|---|---|---|---|---|
| Response solver (α, β) | ✅ Stable | default | Modern unified solver; restart-safe, structured diagnostics | [polarizability](guides/polarizability.md), [hyperpolarizability](guides/hyperpolarizability.md) |
| madqc orchestration | ✅ Stable | default | One SCF→response driver, one input deck; `.out` human summary + `results.json` (rank-0, atomic, failure records) | [`madqc/README.md`](../../madqc/README.md), `MIGRATION_FROM_V2.md` |
| Protocol ladder (honest-climb) | ✅ Stable | automatic | Coarse protocol levels seed finer ones even when unconverged; properties carry per-row accuracy of the states that built them | [excited_states](guides/excited_states.md) |
| State-parallel FD | ✅ Stable | `--fd-subworlds=P` (per node; 0 = single-world) | Faster + much less per-rank memory via node-aligned subworlds | [parallelism](guides/parallelism.md) |
| FD exchange tensor | ✅ Stable (opt-in) | `--fd-tensor` (FD), `--es-tensor` (ES γ) | Shared convolution tensors + per-protocol g0 cache + tiling (bounds n² memory; required at n≳34) | [parallelism](guides/parallelism.md), [formalism](guides/formalism.md) |
| DALTON warm-start | ✅ Stable | `seed dalton` in the deck; `seed_from_dalton` tool (used with response `seed dalton`) | Seed the SCF, response and excited-state solves from a DALTON calculation — fewer iterations and correct root selection; uses the explicitly requested protocol ladder | [DALTON warm-start](guides/dalton_warm_start.md) |
| HDF5 analysis utilities | Separate optional tools; saved states in HDF5 not available | tools `seed_es_from_hdf5`, `dump_mra_trees --coeffs` (build `-DMADNESS_ENABLE_HDF5=ON`); deck `io { backend hdf5 }` and response `hdf5` are refused | Interop/inspection of single functions with HDF5 tooling | [`madqc/HDF5_IO.md`](../../madqc/HDF5_IO.md) |
| MRA visualization export | ✅ Stable (NP=1) | build `-DMADNESS_ENABLE_VTK`; `dump_mra_trees --htg/--amr/--coeffs` | Inspect trees + response orbitals/ρ⁽¹⁾ in ParaView; native `.mad.h5` coefficient archive | — |

## Response properties

| Property | Status | Notes |
|---|---|---|
| Polarizability α (static + dynamic) | ✅ Stable | per-row accuracy (`row_accuracy`) recorded with every tensor; benchmarked in the published literature |
| First hyperpolarizability β (static + SHG) | ✅ Stable | 2n+1 contraction of the one quadratic source ((P,Q) builder, default since 2026-09-09); rows carry accuracy; SHG ω=0.1 validated vs DALTON to ≤0.4 % (H₂O) |
| Single-component Raman | ✅ Stable | β(dipole; dipole, nuclear) for one (atom, axis) via `raman.nuc_atom`/`raman.nuc_axis`; rows carry accuracy; same quadratic source as β (finite-frequency DALTON FD reference pending) |
| Excited states (TDA / Full RPA) | ✅ Stable (closed shell) | eigenpairs + oscillator strengths; protocol climb + optional DALTON seeding |
| Two-photon absorption (2PA) | 🟡 Preliminary (closed-shell singlets) | single-residue tensor + Monson–McClain observables; working equations being finalized ([guide](guides/two_photon_absorption.md)) |
| Full-tensor Raman + normal-mode spectrum | 🟡 Preliminary (closed shell) | `raman.nuc_atom -1`: all 3N coordinates, Hessian from the nuclear response states, frequencies, activities and depolarization ratios under `properties.vibrational_analysis` / `raman_spectra`; qctest `response_lih_raman_full`; read against the archived v2 LiH numbers, no independent reference yet ([guide](guides/raman.md)) |
| Resonance Raman | 🔬 In development | gated on the excited-state/response path |
| Open-shell HF driven states | Shared lifecycle integrated | Alpha/beta and nuclear contractions, open-shell excited states and non-HF response kernels remain unavailable. |

## Known limits (release notes)

- **Shared restart uses native archives.** Optional HDF5 tools are separate; the
  madqc shared response path rejects HDF5 restart.
- **Large-molecule dynamics on small subworlds**: 20+-occupied Full solves at k8+
  can exceed the hang-watchdog on 2-rank subworlds (`MAD_WAIT_TIMEOUT` raises it);
  prefer more ranks per subworld or the single-world path for the finest protocol level.
- **Visualization export** is single-rank (NP=1); production restart I/O is not.

## Roadmap — madqc as the comprehensive QC driver

From the architecture review ([`madqc/ARCHITECTURE_ROADMAP.md`](../../madqc/ARCHITECTURE_ROADMAP.md)):
StepContext dataflow (typed task-to-task handoff — also the path to close CC2/OEP
chaining), a first-class `optimize` workflow, properties at every optimization
step, finite-difference higher-order properties, and parallel HDF5. Also tracked:
state-parallel auto-selection, ES state-parallel, and further full-Raman validation.
