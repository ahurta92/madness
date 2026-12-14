# DALTON warm-start

Current madqc uses native shared restart archives. Set the desired starting
precision explicitly in `dft.protocol`; `seed.es_warmup` is a retired input
(the old `seed.start_rung` is gone). Historical HDF5/archive details below describe the older
import path, not the shared-checkpoint interface.

Seed a MADNESS calculation from a converged DALTON calculation: project DALTON's
orbitals or response vectors onto the multiresolution grid and start the MADNESS
solve from there instead of from a cold guess.

## Why

MADNESS converges to its own basis-set-free solution regardless of where it
starts, so a seed **never changes the answer**. It buys two other things:

1. **Cost** — far fewer iterations, because a converged Gaussian-basis solution is
   already close to the MRA solution.
2. **Correct state selection** — for excited states this matters more than the
   speed. A cold guess can converge onto a *different set of roots* than intended
   (skipping a state and picking up a higher one); seeding from DALTON's
   eigenvectors steers the solver onto the intended manifold.

The second point is the reason to care even when runtime is not the constraint: if
you need *the same states* DALTON found — to compare, or to compute a residue
property like two-photon absorption at a specific state — the seed is what makes
those runs comparable.

## What can be seeded

| target | tool | DALTON input | status |
|---|---|---|---|
| Excited states, TDA | `seed_from_dalton` | `RSPVEC` (excitation eigenvectors) | ✅ |
| Excited states, Full/RPA | `seed_from_dalton --full` | `RSPVEC` (X and Y blocks) | ✅ |
| Frequency-dependent response | in-solver, response `seed dalton` | `RSPVEC` (linear-response N(ω), exact frequency; `dalton.freq_tol` for nearest) | ✅ |
| Excited states, in-solver | response `seed dalton` | `RSPVEC` (EXCITLAB records) | ✅ |
| Ground state, in-solver | dft `seed dalton` (madqc pre-run hook, `seeds/ground_state/`) | `molden.inp` | ✅ |

DALTON writes two files we consume, both from an ordinary run:

- **`molden.inp`** — MO coefficients, basis, and geometry, in portable text. The
  source for the ground-state seed and for the AO→MO projection used by all seeds.
- **`RSPVEC`** — converged response vectors: the excitation eigenvectors (with the
  de-excitation `Y` block for RPA) and the linear-response vectors at whatever
  frequencies were requested.

DALTON's own binary restart (`SIRIUS.RST`) is *not* needed — `molden.inp` carries
the orbitals portably.

## Ground state

The ground-state seed is made by `madqc` itself: dft `seed dalton` with
`io.dalton.dir` pointing at a folder that holds `molden.inp` (loose or in a unique
`*.tar.gz`; `RSPVEC` is not needed for the ground state). The occupied molden
orbitals are projected at the deck's box and first protocol level,
Löwdin-orthonormalized and written to `<run>/seeds/ground_state/`; the SCF starts
from them and re-converges to its own MRA minimum. (The former
`seed_moldft_from_dalton` tool, which wrote a loose `<prefix>.restartdata`, is
retired: nothing reads a loose restart file unless `seed file` names it.)

## Excited states

```bash
seed_from_dalton --rspvec=<dalton>/RSPVEC --molden=<dalton>/molden.inp \
                 --n-occ=5 --roots=0,1,2,3 --omegas=<w0>,<w1>,<w2>,<w3> \
                 --full --run-dir=<run> --thresh=1e-4
```

Writes one N-root excited-state seed, `<run>/seeds/response/excited-<model>/`,
whose lineage records its source as `dalton`. The next response run in that run
folder starts the set from it only with `seed dalton` in the response block (and
`dalton.dir`, the Dalton directory the tool read); without it the seed is ignored
with one line. madqc's own import then finds a Dalton seed with matching settings
and leaves it as the tool wrote it. Notes:

- **Match the bundle type to the solve.** `--full` writes a Full/RPA (X,Y) bundle
  for an `--es-full` solve; without it the bundle is TDA. A TDA bundle handed to a
  Full solve is rejected and the run falls back to the cold guess, so this must
  line up.
- **`--omegas` are the DALTON excitation energies** for the roots you list — they
  seed the eigenvalues alongside the vectors.
- If the DALTON run was CIS/TDA (no `Y` block), `--full` promotes with `Y = 0`.

The tool reports the RPA metric `‖X‖²−‖Y‖²` per root as a sanity check; it should
be ~0.5 in the spatial-orbital normalization used here.

### A seeded excited-state solve tracks the seeded states

**A seeded ES solve refines the states you hand it — it does not search for the
N lowest.** If the seeding basis cannot describe a low-lying state (e.g. a diffuse
state seeded from a non-augmented basis), its eigenvector for that root is a
*different, higher* state, and the seeded MRA solve will faithfully converge that
state — fast, `converged=true`, and silently in place of the true N-th lowest
(observed on H2O/cc-pVDZ: seeded root 3 → 0.4626 au in 2 iterations, while the
true 4th-lowest is 0.4096 au). This is a feature when you target a *specific*
state (2PA residues) and a trap when you mean "give me the N lowest". Every
seeded solve therefore prints a `[SEED-GUARD]` block — per-root seed overlap,
seed ω, and ω shift — with a loud warning on basin escape (overlap < 0.5
with every seed root) and a note when the solve was pure tracking. The guard is
saved with the roots in the excited-set node (`details.seed_guard` in the
record of `states/response/excited-<model>/`, shown by `madqc --states`), and reported per root as
`seed_match` in `results.json` and as a `seed overlap` column in the summary.
When a reference ladder from a better basis is available (validation
campaigns), compare the reported energies against it by hand — the guard
records them for exactly that purpose.

## Choosing where to start the protocol ladder

MADNESS normally climbs a resolution ladder — a cheap coarse protocol level to reach the
right basin, then the production protocol level. **A seeded run does not need the coarse
protocol level**, and skipping it is the fastest route: the seed already provides what the
coarse protocol level exists to produce.

This also removes a failure mode rather than just saving time: the coarse protocol level is
where a cold guess can latch onto the wrong set of roots, so a seeded run that
enters directly at the production resolution both runs faster and selects states
more reliably. A cold run, by contrast, *needs* the coarse protocol level — forced to skip
it, it spends every iteration at the expensive resolution and is the slowest
configuration of all.

Practical recipe: seed at the resolution you intend to run, and start there.

## Verifying a seed did what you think

Seeds fail quietly — a rejected bundle or a mis-scaled projection produces a run
that looks normal but is really a cold start (or worse). Three cheap checks, worth
doing before trusting any new seeded workflow:

1. **Confirm it loaded.** The log states whether the state was resumed and whether
   the protocol key matched exactly. A silent fall-back to the cold guess is the
   most common failure.
2. **Check an invariant.** Electron count / kinetic energy for a ground state (a
   doubled or halved density shows up immediately); the RPA metric for an
   excited-state bundle.
3. **Compare the converged result to a cold run.** They must agree — the seed
   changes the path, not the destination. If they differ, the seed is wrong, not
   better.

## In-solver seeding from the deck (`seed dalton`)

Every stage can be seeded from ONE DALTON directory named in the deck
(`io.dalton.dir`), without running the projection tools by hand. A block reads
the seed only when it says `seed dalton`; `dalton.dir` without any `seed dalton`
is an input error (see "Restart, seed, guess" in `src/apps/madqc/README.md`):

```
dft
  protocol [1e-6]        # request a single fine stage explicitly
  seed     dalton        # the ground state starts from the molden orbitals
end
io
  backend    native                        # shared restart archives
  dalton.dir /path/to/dalton/seed          # run-wide seed: loose RSPVEC + molden.inp, or a unique *.tar.gz
end
response
  seed            dalton                    # response states start from the RSPVEC records
  dalton.freq_tol 0.01                      # nearest DALTON N(ω) for legs not in the RSPVEC
  dalton.es_y     zero                      # zero | dalton: write the DALTON Y block into the ES seed?
end
```

`dalton.dir` and the backend are deck-level (`io`) because they serve every
stage — the SCF, the frequency-dependent legs and the excited states. The
response-block `dalton.dir` and `hdf5` aliases are retired (step 6.4), and
`seed.freq_tol` / `seed.es_y` are now `dalton.freq_tol` / `dalton.es_y`.

- **Ground state.** With dft `seed dalton`, `madqc` installs a pre-run hook on the
  SCF application: when the ground state has no saved state (or `restart none`),
  the molden orbitals are projected (Löwdin-orthonormalized) and written once to
  `<run>/seeds/ground_state/` (a node of kind `seed`; its lineage names the Dalton
  directory, the molden file and the geometry check), and the SCF starts from
  them. A rerun that needs the seed again reuses it. A saved ground state always
  wins over the seed.
- **Frequency-dependent response.** A dipole FD leg whose frequency matches an
  `XDIPLEN` record to 1e-9 au starts from that vector. Derived legs (the two-photon
  legs at ω_f/2) never match; `dalton.freq_tol > 0` takes the closest record within
  the tolerance as its seed (`seed_kind = dalton_nearest` in the metadata).
- **Excited states.** `EXCITLAB` records (sorted by energy) become the seed
  `<run>/seeds/response/excited-<model>/` at the active protocol, gauge-rotated
  onto the MRA orbitals and Q-projected; a set with a save of its own wins, and a
  seed is only a starting point (never a saved state, never changed by a solve). The Full
  solver does not start from that bundle directly: an iteration-0 bundle is routed
  seed → KAIN-free TDA warm-up (`excited.tda_warmup_iters` steps from the seed's X
  block) → promotion to Full with y = 0, the same path the cold guess takes. A
  seed handed straight to the Full solver has a residual of order 0.1 against the
  MRA operator and ran to the −ε_core ghost within three iterations on H₂O, LiH
  and C₂H₄ (2026-09-10), with or without the DALTON de-excitation block; the
  TDA-converged start the cold path provides is what the Full solver needs.
  `dalton.es_y` (`zero` default, `dalton`) selects whether the DALTON Y block is
  written into the bundle at all; it is discarded by the warm-up either way.

  The standalone tool `seed_from_dalton --roots=... --omegas=...` indexes
  `EXCITLAB` records in **file** order, which is not energy order for
  `**PROPERTIES .EXCITA` outputs; pass the omegas in that order or prefer the
  in-solver `dalton.dir` path, which sorts by energy.

DALTON side, learned the hard way:

- `*LINEAR` and `*QUADRA` cannot share one `**RESPONSE` block ("RSPSYM: BOTH LR AND
  QR CALC SPECIFIED"). Use `**PROPERTIES .EXCITA` for the excitation vectors (it
  writes `EXCITLAB` records) together with `**RESPONSE *LINEAR .FREQUENCIES` for the
  N(ω) grid, or split into two runs and merge.
- The scratch tarball is `<dal>_<mol>.tar.gz`, or `<dal>.tar.gz` when the two
  stems coincide.

The gecko `SeededCampaign` (madness-workspace/workflow) writes these decks and the
SLURM chain (DALTON seed → madqc) for the closeout molecules.

## Scope

Closed-shell, matching the response engine's scope. The projection tools run on a
single rank (`NP=1`); the seeded solve itself has no such restriction.

See also: [excited states](excited_states.md),
[two-photon absorption](two_photon_absorption.md).
