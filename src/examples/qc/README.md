# Quantum-chemistry example decks (`qctest`)

**Driver migration (2026-11-19):** these cases run through `madqc`. SCF blocks
for `scf`/`response` now use explicit metric names; response and Nemo controls
remain engine-specific pending adoption. Numerical references and comparison
tolerances are unchanged. See the
[test migration index](../../../docs/design/madqc-driver-test-migration.md).

Every directory here is a **complete, CI-verified `madqc` calculation**: an input
deck, the one-liner that runs it, the results it must produce, and a reference
run. They serve three purposes at once, which is the point — a deck that is
documentation but not a test rots, and a test that is not a deck teaches nobody.

1. **Copy-paste starting points.** Each `*.in` is a working deck for one
   workflow. Nothing here is templated or generated.
2. **Integration tests.** Registered with ctest under the `qctest` label, so a
   deck cannot silently stop working.
3. **Ground truth for agents.** When asked "what does a CIS input look like",
   the answer is a file in this directory that provably ran, not prose that may
   describe knobs which no longer exist.

The [madqc migration test index](../../../docs/design/madqc-test-index.md)
records stable test intent, numerical-reference provenance and assertion mappings.
Its first curated cases are helium HF and DALTON-reference water LDA alpha;
the wider response coverage matrix remains an acceptance requirement.

## Running a case

```bash
cd nemo_he_hf
./run.sh                  # uses `madqc` from PATH
MADQC=/path/to/build/src/apps/madqc/madqc ./run.sh    # or point it at a build tree
```

Via ctest, from a configured build directory:

```bash
ctest -L qctest                        # every case
ctest -L qctest -LE verylong           # everything but the expensive ones
ctest -R "madness/test/qc/nemo_he_hf"  # one case
cmake --build . --target check-qctest-madness
```

**Every run starts from an empty working directory.** `madqc` restarts from what an
earlier run left there (a ground state or response from its saved states under
`<case>/<prefix>/states/`, the other applications from `<prefix>.restartdata.*` in
their task directory), so a second run in the same directory converges onto the first
run's orbitals rather than solving the deck. `run_qctest.py` therefore erases the working directory
before staging the case. It only does so where it can tell the directory is a scratch
one -- empty, carrying the `.qctest_workdir` marker, or holding this case's own output
-- and otherwise refuses rather than deleting; `--clean` overrides.

Cases tagged `short` or `medium` are also picked up by `check-short-madness`
(`ctest -L "short|medium"`), so they gate CI along with the unit tests.

**A deck naming a functional beyond `lda` needs libxc.** Without it,
`xcfunctional_ldaonly.cc` stands in and understands only `lda` and `hf`;
anything else throws at the first potential evaluation. Such cases are therefore
registered under `if (TARGET Libxc::xc)` in `CMakeLists.txt` and simply do not
exist in a build without libxc -- which is the case for every Ubuntu cell in CI
today. That constraint, not preference, is why almost everything here is
`xc hf`.

## Cases

Wall times are measured on node26 (96 cores, `MAD_NUM_THREADS=20`), except
`scf_lih_pbe_d3`, which was measured on a laptop (8 threads) because node26 has
no simple-dftd3 to register it with. That laptop is not uniformly slower: it ran
`scf_he_hf` in 4.9 s against node26's 5 s but `oep_be_oaep` in 39 s against 28 s,
so treat the 12 s as an upper bound of the same order, and re-measure it on
node26 once simple-dftd3 is available there.

The seven `response_*` cases were measured on a Seawulf Milan node at
`MAD_NUM_THREADS=7` (the thread count their `CMakeLists.txt` comments
record), not on node26: `response_he_alpha` just over the `short` boundary at
10 s and so registered `medium`, `response_h2_es_tda` and `response_h2_es_rpa`
a handful of seconds inside `medium`, `response_lih_beta` well inside `long`, and
`response_h2o_raman_tpa` — the nightly case — `verylong` at 1951 s, well
inside the 7200 s ctest timeout; re-measure before leaning on those tiers.
† `response_h2_es_rpa_nokain` was measured on a Neoverse-N1 host, where
`response_h2_es_rpa` itself takes 32 s, so it costs the same as its parent and
is registered `medium` with it.
`response_h2o_tpa` and `response_h2o_tpa_seeded` were measured on the same
host, concurrently with each other and with a CI runner; treat those times as
upper bounds.
The four `response_*_alpha` DFT cases compare against DALTON, not against a
MADNESS reference: each `reference/*.results.json` carries only the checked
keys, filled with DALTON t-aug-cc-pVQZ values, and says so in its
`reference_source` field, with the DALTON inputs and output in
`dalton_reference/`. Do not regenerate them with `--update`; that would replace
DALTON's numbers with MADNESS's own. They were timed on the same Neoverse-N1 host.

| Case | `--wf=` | System | Demonstrates | Time | Tier |
|------|---------|--------|--------------|------|------|
| `scf_he_hf` | `scf` | He | the minimal deck — start here | 5 s | short |
| `scf_he_hf_mpi` | `scf` | He | same deck on 2 MPI ranks; thread budget and `--bind-to none` | 7 s | short |
| `nemo_he_hf` | `nemo` | He | regularized (nuclear-cusp-free) orbitals | 12 s | short |
| `nemo_he_pbe` | `nemo` | He | the only DFT deck on the nemo path — the regularized density-gradient path, and why its value is 70 uHa below the moldft one at the same settings | 12 s | medium |
| `nemo_he_tpss` | `nemo` | He | meta-GGA on the nemo path — tau from the nemos via the psi = R F product rule, and the non-multiplicative term with the R factors cancelled analytically | 24 s | medium |
| `nemo_lih_pbe_weak` | `nemo` | LiH | the weak form of the semilocal xc potential (`xc_weak_gga`) — the divergence moved onto the Green's function via a per-orbital flux, cross-checked against the multiplicative form | 23 s | medium |
| `scf_li_tpss` | `scf` | Li | the only open-shell meta-GGA — unequal spin densities, hence the spin-polarized sigma matrix and the cross-spin flux term | 15 s | medium |
| `scf_ne_psp` | `scf` | Ne | pseudopotentials with `psp_calc true` (GTH, valence only, 8 electrons); its reference is validated against the `pure_ae false` route of the pre-6.3 build | 13 s‡ | medium |
| `scf_ne_psatom` | `scf` | Ne | the same atom written `psNe` (one pseudo-atom, no `psp_calc`); same energy as `scf_ne_psp` | 13 s‡ | medium |
| `scf_ne_psatom_after_ae_refused` | `scf` | Ne | refusal: an all-electron ground state is saved, then a `psNe` run under the same prefix must be refused ("SCF model differs"), not reuse it | 23 s‡ | medium |
| `scf_he_pbe0` | `scf` | He | the only hybrid — exact exchange plus a semilocal functional | 9 s | medium |
| `scf_he_tpss` | `scf` | He | the only meta-GGA — the non-multiplicative kinetic-energy-density term | 17 s | medium |
| `oep_be_oaep` | `oep` | Be | optimized effective potential, OAEP model; virial diagnostics | 28 s | medium |
| `cis_he_singlets` | `cis` | He | CIS excited states; the `tdhf` group | 9 s | medium |
| `response_he_alpha` | `response` | He | linear response: static + dynamic α_zz at one protocol level; the task-record envelope | 10 s | medium |
| `response_h2_es_tda` | `response` | H₂ | the lowest TDA excitation energy (`excited.*`), one protocol level | 21 s | medium |
| `response_h2_es_rpa` | `response` | H₂ | the same at RPA (`excited.tda false`) | 24 s | medium |
| `response_h2_es_rpa_nokain` | `response` | H₂ | the RPA deck with `freq.kain false` and `excited.kain false`: the excited states' own KAIN switch reaches the ES solve (review C3), and the looser FD stop without KAIN shows in α | 31 s† | medium |
| `response_h2_es_rpa_capped` | `response` | H₂ | the RPA deck stopped at `freq.maxiter 2` and `excited.maxiter 3`: the run must exit non-zero and still report `run.stop_reason unconverged`, both states in `run.unconverged`, and each state's status, update count and residuals (`expect_exit nonzero`; no reference) | 12 s‡ | medium |
| `response_lih_beta` | `response` | LiH | static β_zzz (`properties [polarizability, hyperpolarizability]`) plus α_zz, one protocol level | 42 s | long |
| `response_h2o_raman_tpa` | `response` | H₂O | at the HF/aug-cc-pVQZ optimized geometry: α(0) xyz, one Raman component, two RPA excited states and their 2PA — the nightly case | 1951 s | verylong |
| `response_lih_raman_full` | `response` | LiH | **full vibrational Raman** (both raman lists empty): all six polarizability-gradient coordinates, the Hessian from the same nuclear response states, the stretch frequency, Raman activity and depolarization ratio | 257 s† | verylong |
| `response_h2o_tpa` | `response` | H₂O | two RPA roots + their 2PA from the cold guess; the unseeded half of a pair | 3319 s† | verylong |
| `response_h2o_tpa_seeded` | `response` | H₂O | the same seeded from DALTON (`seed dalton` with `io.dalton.dir`, a committed HF/aug-cc-pVDZ `.TWO-PHOTON` run): SCF, ES and the 2PA legs all start from the seed; iteration caps below the cold counts and seed-guard overlaps | 2621–3320 s† | verylong |
| `response_f_doublet_beta` | `response` | F | **open shell**, doublet (`nopen 1`): static + dynamic β requested; pins that the legs converge and the quadratic source is refused | 287 s | verylong |
| `response_c_triplet_beta` | `response` | C | **open shell**, triplet (`nopen 2`): the same, with two unpaired electrons | 305 s | verylong |
| `response_he_lda_alpha` | `response` | He | LDA α(0), α(0.05) **against DALTON** (t-aug-cc-pVQZ): `reference/` holds DALTON's numbers, not a MADNESS run | 22 s† | medium |
| `response_he_pbe0_alpha` | `response` | He | the same with PBE0 (hybrid: f_xc plus exact exchange in the response) | 52 s† | long |
| `response_h2o_lda_alpha` | `response` | H₂O | LDA α diagonal at 0 and 0.05 **against DALTON** t-aug-cc-pVQZ | 512 s† | verylong |
| `response_h2o_pbe0_alpha` | `response` | H₂O | the same with PBE0 | 4581 s† | verylong |
| `scf_lih_pbe_d3` | `scf` | LiH | Grimme D3 dispersion in the energy *and* the single-point gradient (needs simple-dftd3 + libxc) | 12 s | medium |
| `scf_h2o_hf` | `scf` | H₂O | `protocol` ladder 1e-4 → 1e-6 | 38 s | long |
| `scf_lih_optimize_tight` | `scf` + `--optimize` | LiH | optimizer thresholds pinned explicitly in the `optimization` group | 38 s | long |
| `scf_lih_optimize` | `scf` + `--optimize` | LiH | geometry optimization as its own task, moldft reference | 37 s | long |
| `nemo_lih_optimize` | `nemo` + `--optimize` | LiH | the same, on a nemo reference | 77 s | long |
| `scf_h2o_lda_optimize` | `scf` + `--optimize` | H₂O | the only polyatomic optimization, the only one on a functional, and the only one at the default `eprec` | 74 s | long |
| `nemo_h2o_canon` | `nemo` | H₂O | `localize canon` | 75 s | long |
| `nemo_h2o_boys` | `nemo` | H₂O | `localize boys` | 83 s | long |
| `nemo_h2o_new` | `nemo` | H₂O | `localize new` | 79 s | long |
| `mp2_he_corr` | `mp2` | He | MP2 correlation energy; fixed `k` | 790 s | verylong |
| `lrcc2_he_excited` | `cc2` | He | CC2 ground state + LR-CC2 excitation | 6744 s | verylong |

‡ measured on dd (aarch64) at `MAD_NUM_THREADS=16`, not on node26.

`scf_ne_psp` checks pseudopotentials with `psp_calc true`. Its reference was
produced by this case's own run and then validated by a second route: the same
deck with `pure_ae false` written by hand, run by the madqc built before the
pseudopotential fix (`1edc3f8ad`, which needed `gth.xml` in its working
folders), gave −34.6948983727 Eh against the reference's −34.6948982540 Eh
(1.2e-7, inside the case's 1e-5). `scf_ne_psatom` writes the same atom as
`psNe` and has its own reference, −34.6948983726 Eh, 1.2e-7 from
`scf_ne_psp`'s. Before step 6.5 that deck ran all-electron (−128.5468 Eh, 5
orbitals): madqc writes the SCF input it hands the engine with
`Molecule::print`, which dropped the `ps` prefix, so a lone pseudo-atom lost
its flag, and after an all-electron save it reused that state.
`scf_ne_psatom_after_ae_refused` pins the second half. Only `--wf=scf` runs on pseudopotentials;
everything else is refused (see the madqc README and `KNOWN_ISSUES.md`).

The three `nemo_h2o_*` cases are one test split three ways: localization is a
unitary rotation among occupied orbitals, so all three must give the same total
energy. They do, to 2.5e-6 (−76.0681689 / −76.0681714 / −76.0681707), and each
case pins its own value rather than the invariance being asserted in a comment.

`scf_he_hf_mpi` reproduces `scf_he_hf`'s energy to 2.2e-15 on 2 ranks. It gates on
`requires: {"mpi": true, "threads": 16}` and **skips** below that: 2 ranks x (3
workers + 1 comm) is 8 MADNESS threads before MPI's own progress threads, so on an
8-core machine it oversubscribes and never finishes — 7 s on a 96-core node was a
timeout on an 8-core laptop. Its `run.sh` therefore sets the per-rank worker count
from `MPI_WORKERS` rather than inheriting `MAD_NUM_THREADS`, which by convention
means *per job*, not per rank.

**Known failure in this version:** `scf_lih_optimize`, `scf_lih_optimize_tight`
and `scf_h2o_lda_optimize` stop at the second geometry with `SCF model differs
from the saved state`; they are registered as expected failures (`WILL_FAIL`)
until the fix planned after the release. `nemo_lih_optimize` works.

The four optimization cases all use `--optimize --wf=<scf|nemo>`, which since the
in-SCF `dft gopt` form was removed is the only way to optimize a geometry.

`scf_lih_optimize` and `scf_lih_optimize_tight` are the same molecule at two
threshold settings: the first at the derived defaults (gtol 1e-4), the second
with `gtol`/`xtol`/`gradient_precision` pinned in the `optimization` group at the
values the retired in-SCF path used to impose (gtol 1e-5). Same minimum,
different stopping point. When the in-SCF path was removed the tight case
reproduced its numbers exactly, which is what established that moving the
optimizer out of the SCF changed no arithmetic — only who chooses the thresholds.

Both assert `max_gradient` as `max: <gtol>`, not against the reference. At
`dconv 1e-4` the gradient at one geometry depends on where the SCF started by up
to ~7e-5 (with `restart auto` each step starts from the previous step's AO
projections, while a cold start uses the atomic guess), so the point inside gtol
where the optimizer stops is a property of the trajectory, not of the minimum.
The references' own `max_gradient` values (4.0e-07, 9.1e-07) came from
trajectories that today's code does not follow; the energy and geometry checks
still hold against them.

`nemo_lih_optimize` lands at r = 3.034271, the difference between a regularized
and a plain SCF reference.

All four converge on the criteria rather than through MolOpt's "insufficient
precision" escape; if one ever starts taking a single step and stopping, suspect
`gradient_precision` being set above the gradient's real noise floor, which both
disarms that escape and clamps `gtol` from below. The nemo case is also the
regression test for a wavefunction that is *not* re-solved as the nuclei move —
`Nemo::value` skips the SCF when the orbitals are already converged to the
requested threshold, and if that flag survives a geometry change the optimizer
walks a frozen wavefunction. The symptom is `delta-e` of exactly 0.0 across
iterations, which is why `final_energy` is checked to 1e-6 there rather than the
usual 1e-5: the frozen-wavefunction answer is off by only 9e-6.

`scf_lih_optimize_tight` is the case that detects a broken gradient projection,
and the key it leans on is behavioral rather than energetic:
`optimization_results.max_gradient`. MolOpt projects translations and rotations
out of the gradient before testing convergence; drop that projection and the raw
net force (1.6e-4 here, an identical dE/dz on both atoms) never reaches `gtol`,
so the run burns every cycle at a geometry that stopped moving — while the energy
and the bond length stay well inside any sane tolerance. Asserting the energy
alone would not notice. That is also why this case pins `gtol` at 1e-5 rather
than taking the derived 1e-4: a threshold *above* the spurious net force cannot
tell a projected gradient from an unprojected one. `max_gradient` carries
`"allow_zero": true` because a converged gradient is legitimately near zero.

`nsteps` is deliberately not asserted in any of the four. A step count is a
discrete function of continuous quantities that vary run to run, and pinning it
with `tol: 0` made these cases fail on unrelated numerical changes.

There is deliberately **no plain-CC2 case**: a `calc_type cc2` ground state on
helium measured 1833 s, and `lrcc2_he_excited` already solves that ground state on
its way to the excitation.

## Anatomy of a case

```
scf_h2o_hf/
  scf_h2o_hf.in                       the deck
  run.sh                              one line: exec ${MADQC:-madqc} --wf=scf scf_h2o_hf.in
  check.json                          which results are checked, and how tightly
  reference/scf_h2o_hf.results.json   compared numerically against a fresh run
  reference/scf_h2o_hf.out            what a correct run looks like -- never compared
```

A case of another workflow (nemo, cis, cc2, mp2, oep, `--optimize`) has
`reference/<case>.calc_info.json` in place of the `results.json` reference:
a case keeps a reference for each file its checks read, and no other.

**The deck is named after the case.** `madqc` derives its output prefix from the
deck's filename, so `scf_h2o_hf.in` produces `scf_h2o_hf.out` and the run folder
`scf_h2o_hf/`, which holds `results.json`. A deck named literally `input` is
special-cased to the default prefix `mad` (see `ParameterManager.hpp`) — hence
the convention.

**`<prefix>.calc_info.json` is written only by a workflow that includes an
application with no `results.json` entry** (nemo, cis, cc2, mp2, oep,
`--optimize`), and then in full. A workflow of ground state and response only
(`--wf=scf`, `--wf=response`) writes none; the applications with an entry are
listed in one place, `results_json_applications()` in
`src/madness/chem/Applications.hpp`.

**`run.sh` is one line** and honours `${MADQC}` so the same file works for a user
with an installed binary and for ctest against a build tree. MPI cases use
`${MPIEXEC}` / `${NP}` the same way. A case may `exit 77` to skip itself.

**`reference/*.out` is checked in but never diffed.** It carries wall times,
paths and host details; comparing it would be permanently red. It is there to be
read.

**`check.json` is the assertion list**, which also documents which
result keys carry the meaningful results:

```json
{
  "description": "Hartree-Fock single point on water",
  "checks": [
    {"key": ["calculations", {"calculation_id": "ground_state"}, "properties", "total_energy", "value"], "file": "results", "tol": 1e-5},
    {"key": ["calculations", {"calculation_id": "ground_state"}, "properties", "orbital_energies", "value", "alpha", 0], "file": "results", "tol": 1e-3},
    {"key": ["calculations", {"calculation_id": "ground_state"}, "properties", "total_energy", "status"], "file": "results", "tol": 0}
  ]
}
```

`file` names the file a check reads: `"results"` is `<prefix>/results.json`,
compared with `reference/<case>.results.json`; `"calc_info"`, the default, is
`<prefix>.calc_info.json`, compared with `reference/<case>.calc_info.json`. The
scf and response cases read only `results.json` (those runs write no
`calc_info.json`); the other workflows (nemo, cis, cc2, mp2, oep, `--optimize`)
write no `results.json` yet and read `calc_info.json`. A case needs only the
files its checks name: the runner neither expects nor compares the others.

`key` is a path of object keys, list indices and **selectors**. A selector is
an object such as `{"frequency": 0.05}` or `{"root": "es_root_0000"}`: it picks
the one list item whose fields equal it (numbers within 1e-9). `results.json`
identifies its list items by such fields, not by position, so checks select
rather than index. A selector that matches no item, or more than one, fails the
check. `"count": true` checks the number of items in the list at `key` instead
of a value (the number of excited-state roots, for example). A **wildcard**
`{"match": "dipole_*"}` selects every key of an object that matches the
shell-style pattern; it is valid only with `max` or `min`, which then bound
every selected value, and the check fails naming the first key that breaks the
bound. A pattern that selects nothing fails the check. The two-photon cases use
it to bound the iterations of their dipole states, whose names carry half a
root's energy and so move with the roots. Each
check then carries one or more of:

- `tol` — an absolute tolerance against the reference; `0` means "must match
  exactly", and ints, strings and booleans always compare exactly.
- `rtol` — a relative tolerance, |run − reference| ≤ `rtol` · |reference|. A
  reference of exactly zero is rejected (the bound would be zero) unless
  `allow_zero` is set, in which case the run must reproduce the zero.
- `max` — an upper bound on the *produced* value alone; the reference is not
  consulted. Use it for iteration counts and residuals, where the reference is a
  budget rather than a number to reproduce. It may be combined with `tol` or
  `rtol` in the same entry.
- `min` — a lower bound on the produced value alone, the mirror of `max` (for
  example a seed overlap that must stay above 0.99).
- `equals` — the produced value must be exactly this JSON value (a string,
  number, bool or object); the reference is not consulted. Use it for fixed
  facts of a run, such as what the ground state started from
  (`start.seed.kind` `"dalton"`), so a check can be added without regenerating a
  reference. It is the entry's only mode.

Any other field in a check fails it, so a misspelt mode cannot quietly turn
into an exact comparison.

A key absent from either file is a failure, not a skip. Optional
`requires` gates a case on resources — `{"threads": 20}`, `{"mpi": true}`,
`{"env": ["MAD_ROOT_DIR"]}` — and turns it into a ctest skip rather than a
failure.

**A reference value no larger than its own tolerance is rejected.** Such a check
passes for every conceivable result, so it survives any regression. Exactly `0.0`
is the common case: not every field of `calc_info.json` is populated by every
workflow — `tasks[0].scf_total_energy` is filled by the nemo/mp2/cc2 paths but
was left at `0.0` by the plain `scf` and `response` paths (which no longer write
`calc_info.json`), and several of the older scripted tests compare precisely that. A dark state's `1e-26` oscillator strength
checked to `1e-3` is just as empty. Compare a key that carries a value, or set
`"allow_zero": true` where the near-zero is the physics (a symmetry-vanishing
dipole component, a gradient at a stationary point).

The [shared response ladder example](response_shared_ladder/README.md) exercises
per-state restart through `madqc`'s chained regression harness, including tighter
tolerances and added frequencies. It uses the unchanged helium alpha reference.

## Response cases

The `response_*` cases are the regression suite for `madqc --wf=response`
(molresponse): does each property still run, still converge, and still give the
number it gave last time. Every case is one protocol level (`protocol [1e-4]`, `k 6`,
`xc hf`); nothing here is a converged number — the converged numbers live in
the response benchmarks (DALTON comparisons at `1e-6`/`1e-8`), not in CI. The
nightly water case runs at the same HF/aug-cc-pVQZ optimized geometry those
benchmarks use, so its numbers can be read against DALTON to about a percent.

Three things every response `check.json` asserts:

1. **Converged.** `tasks[1].convergence.status == "converged"` (the response
   task's envelope: every state at the finest protocol level converged and
   `run_summary.stop_reason == "complete"`), `n_unconverged == 0`, and
   `convergence.iterations` under a `max` cap of 1.5× the reference count — a
   jump in iterations is a regression even when the number lands.
2. **Same number.** Each asserted property within `tol`/`rtol` of `reference/`:
   α `tol 1e-3` (absolute, au), β `rtol 0.01`, excitation energies `tol 1e-3`,
   2PA `rtol 0.05`, Raman `rtol 0.02`. Every case sets its response-block
   `dconv` explicitly — `1e-4` for `response_he_alpha`, `response_h2_es_tda`,
   `response_h2_es_rpa` and `response_lih_beta`, `1e-3` for
   `response_h2o_raman_tpa` (see the gate note below) — so none of them falls
   back on the derived `100 × thresh`. Repeating a case against a reference
   generated from the same build moves the asserted numbers by ~1e-15
   (measured: 5e-15 on He's α_zz, 1e-15 on both H₂ roots), i.e. floating-point
   reassociation from thread scheduling and nothing else. The tolerances above
   are therefore a floor, not a spread estimate: they are ~12 orders of
   magnitude above the noise, so a check cannot flap, and a solver change that
   legitimately moves one of these (still coarsely converged) iterates lands as
   a reference update someone has to justify rather than as a silent pass.
3. **Envelope intact.** `precision.k`, `precision.protocol_key`, `type`,
   `stop_reason` compared exactly.

Wall time is recorded in the reference (`provenance.wall_s`,
`run_info.timing`) and never asserted: a wall-time gate on a shared node is
noise.

`response_h2o_raman_tpa` pins the FD relative gate. Its Raman leg's
nuclear-displacement response is ~10³ larger than a dipole leg's; under the old
absolute gate (`bsh < 5*dconv`) that leg plateaued near 4e-3 at `dconv 1e-4`
and Raman was dropped, so the deck ran `dconv 1e-3`. The gate is now
`bsh <= 5 dconv (1 + ||x||)` (and likewise for the density), and the deck runs
`dconv 1e-4`. A red on that case's `convergence.status` therefore most likely
means the Raman leg stalled again (`stop_reason complete_with_dropped_beta`) —
a real signal about the solver, not scheduling noise. The Raman value it pins
is a regression baseline, not a converged Raman intensity; the converged
number was validated separately at `1e-6`/`k8`.

Key paths, all in `results.json` under the `response` entry
(`["calculations", {"calculation_id": "response"}, …]`): α is
`properties.polarizability.values[{frequency}].components.<ij>` with `<ij>`
two of `xyz`; β is `properties.hyperpolarizability.values[{frequency_b,
frequency_c}].components.<abc>`; the Raman polarizability gradient is
`properties.polarizability_gradient.values[{frequency}].components.<coordinate>.<ij>`;
excitation energies are `properties.excited_states.values[{root}].excitation_energy`;
2PA is `properties.two_photon_absorption.values[{root}].derived.D_linear`;
each value's `status` is `"complete"` when it was computed from converged
states; what the ground state started from is
`["calculations", {"calculation_id": "ground_state"}, "start"]`: `from` is
`seed` (with `seed.kind`, e.g. `dalton`), `guess`, or `restart` (with
`state_started_from`); per-state iteration counts are `state_metrics.<node>.updates`, and
`state_metrics.<node>.reused` is true when this launch took the state's saved functions as
they were (nothing solved), with
`<node>` the state's folder name (`dipole_z-f0.05000`, `excited-full`); the
scheduler's verdict is `run.stop_reason` and `run.dropped_work`.

The nightly set is the `long`/`verylong` response cases:
`ctest -L qctest -R "madness/test/qc/response_" -LE "short|medium"`. "Nightly"
is a tier, not a schedule: until a scheduled runner exists, those cases run only
when someone invokes them — `cm_qctest nightly` in the author's harness, or the
ctest line above.

**Two cases pin a gap, not a number.** `response_f_doublet_beta` and
`response_c_triplet_beta` run an unrestricted (open-shell) reference and request
static and dynamic β. The response *solver* is shell-generic and every
finite-difference leg in both cases converges, but the quadratic source is
closed-shell only, so the scheduler declines the β (VBC) nodes as out of scope
for an open-shell ground state, records them as dropped with that reason, and
no property row is assembled — no polarizability or hyperpolarizability value
comes back and the run still exits 0. Open-shell α assembly is refused for the same reason
(`calc_executor.hpp:2323`): the assembly readers are hardcoded to the
closed-shell archive layout. These two cases therefore assert the unrestricted
reference (the α and β eigenvalue sets differ in size), the converged legs, and
the recorded drop (`stop_reason`, `dropped_work`). A red on either one means that
behaviour changed, which is the point. When open-shell quadratic response lands,
replace those assertions with β values and regenerate.

### Refusal cases

Three `response_he_*` cases are decks that must be **refused**. Their `check.json` carries `"expect_error": "<text>"` in place of `checks`, and they have no `reference/` directory. A case passes only if all of these hold:

- `madqc` exits non-zero;
- the failure is recorded: with `"file": "results"` (the scf and response
  cases) as an entry of `<prefix>/results.json` with `"status": "failed"` and
  `error.message`, otherwise as a `task_failed` entry of `calc_info.json`;
- that error contains the text.

A run that succeeds, a crash that leaves no record, and a failure for some other reason all fail the case.

With `"file": "input"` the deck must be refused while it is read: `madqc` exits
non-zero, the text is in the run log, and no `results.json` exists.

A case that must **fail after writing its results** carries a top-level
`"expect_exit": "nonzero"` next to ordinary `checks`: the checks run on
`results.json` as usual, and the case passes only if `madqc` also exited
non-zero. `response_h2_es_rpa_capped` is one: a response stopped at its
iteration limits. Its checks are all `equals` or `min`, so it needs no
`reference/` directory (a reference is required only when a check uses `tol`,
`rtol`, or no bound).

| Case | Refused because |
|---|---|
| `response_he_beta_or_refused` | `beta.or`: no quadratic source for optical rectification yet; the key is retired, so the deck is refused at input |
| `response_he_raman_bad_atom` | a `raman.atoms` index beyond the molecule |
| `response_he_lda_beta_refused` | β on a DFT ground state, which needs the unimplemented g''_xc |

Each one replaces a run that used to exit 0 without the property, or fail later with an unnamed error.

## Adding a case

No code, four data files:

1. `mkdir <wf>_<system>_<method>/` and write the deck, named after the directory.
2. Write the one-line `run.sh` and `chmod +x`.
3. Write `check.json` — prefer a handful of physically meaningful quantities
   (total energy, an orbital eigenvalue, an excitation, a tensor component) over
   dumping every key.
4. Generate the reference from a run you have inspected:

   ```bash
   mkdir -p /tmp/qc && cd /tmp/qc
   MADQC=/path/to/build/src/apps/madqc/madqc \
     python3 /path/to/madness/bin/run_qctest.py --case /path/to/src/examples/qc/<case> --update
   ```

5. Register it in `CMakeLists.txt` with a tier you have actually measured:
   `add_qctest(<case> madqc "qctest;short;applications")`.

Tiers, by measured wall time:

| Tier | Wall time | In `check-short-madness`? |
|------|-----------|---------------------------|
| `short` | < 10 s | yes |
| `medium` | < 30 s | yes |
| `long` | < 2 min | no |
| `verylong` | everything slower | no |

`verylong` cases typically also carry `requires.threads`, so small machines skip
them instead of timing out.

These are deliberately tight. `check-short-madness` is `ctest -L "short|medium"`,
so every second in those two tiers is a second on every CI run — a QC calculation
that takes minutes belongs in `long` or `verylong` no matter how interesting it
is. Measure before tagging: the same case can differ several-fold between a
laptop and a cluster node (`cc2_he_corr` is ~7 min on a 96-core node), so tag
from the slowest machine you expect to gate on, not the fastest.

## What does *not* belong here

A qctest case is "run one deck, compare declared result keys". Tests that
exercise *behavior* stay as hand-written scripted tests in `src/apps/madqc/`
(registered with `add_scripted_tests`), because expressing them here would mean
growing `check.json` into a programming language:

| Test | Why it stays Python |
|------|--------------------|
| `test_cis_symmetry_h2o.py` | two chained runs — the second restarts from the first with `no_compute=1` and a different `irrep` |
| `test_molresponse_h2o_alpha_beta_z.py`, `test_molresponse_lih_alpha_raman_beta_xyz.py` | flattens the nested v3 `response_properties` object (property → protocol → rows, tensors expanded per element) and rejects a v2-shaped reference outright, so a stale reference fails loudly instead of passing |
| `test_moldft_restart_e2e.py` (currently disabled) | three sequential runs, including recovery from a corrupted checkpoint |

The line to hold: if the assertion is "these numbers came out right", it is a
qctest case. If it is "this sequence of operations behaves correctly", it is a
scripted test.

**Regenerating a reference is a numerical claim.** `--update` overwrites the
checked-in values; a commit that does so should say why the numbers moved and
that the new ones are right. It is not a way to make a red test green.

## Deck gotchas worth knowing before writing one

- **`protocol` ladder vs. fixed `k`.** `scf` and `response` want
  `protocol [1e-4, 1e-6]`. The correlated (`mp2`, `cc2`) and `oep` paths take
  the reference at a *single* resolution: hand them a reference that climbed the
  ladder and the run mixes resolutions and aborts in the tensor layer. Those
  decks set `k` explicitly.
- **A workflow generally needs its own group block** in the deck (even empty,
  as in `nemo_he_hf`), not just `--wf=`.
- **`molecule` and `geometry` are interchangeable** block names
  (`Molecule::GeometryParameters::input_tag`).
- **Every knob in a group is discoverable**: `madqc --print_parameters=dft`,
  `--print_parameters=response`, and so on. Prefer that over guessing.
- **Under MPI, disable the launcher's default binding.** OpenMPI binds each rank
  to one core, so the MADNESS worker thread and the comm thread that every rank
  spawns when `nranks > 1` end up on the same hwthread. The symptom is not
  slowness but a stall: an SCF wedged in `SCF::loadbal` →
  `WorldDCPmapInterface::redistribute` → `WorldGopInterface::fence`, burning CPU
  and making no progress. `mpiexec --bind-to none` (see
  `scf_he_hf_mpi/run.sh`) fixes it; other launchers spell it differently
  (`--cpu-bind` under SLURM, `PARSEC_MCA_bind_threads=0` for PaRSEC).

Full driver documentation: [`src/apps/madqc/README.md`](../../apps/madqc/README.md).
