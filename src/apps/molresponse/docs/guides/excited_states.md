# Excited States

Vertical excitation energies and transition properties from linear-response
theory — the spectrum a molecule absorbs, and the input the two-photon residue
is built on.

## What it computes

The excitation energies ω<sub>f</sub> and their response eigenvectors, as the
poles of the linear (dipole) response — i.e. the linear-response / random-phase
eigenvalue problem. From the converged roots the engine reports transition
dipoles and oscillator strengths per state. Two closed-shell flavors:

- **TDA** — the Tamm–Dancoff (excitation-only) approximation.
- **Full / RPA** — the paired (X, Y) response; the flavor the two-photon residue
  and dynamic polarizability poles use.

## Status

| configuration | status |
|---|---|
| TDA, closed shell | ✅ supported |
| Full / RPA, closed shell | ✅ supported |
| open shell | 🚧 out of scope (future) |

Roots are solved on the resolution ladder (k climbs with the protocol) with a
warmup + KAIN acceleration; MADNESS is basis-set-free, so the energies converge
in resolution toward the complete-basis limit rather than in a Gaussian basis.

## Preliminary results

*Preliminary — the authoritative campaign lives in a separate results record.*

**Basis-free excitation energies.** Because MADNESS refines toward the
complete-basis limit, it is the reference the finite-basis DALTON numbers
converge onto. Water, lowest excitations (eV), MADNESS at three resolutions vs
DALTON's Gaussian basis ladder:

| water root | 1 | 2 | 3 | 4 (diffuse) |
|---|---|---|---|---|
| DALTON aug-cc-pVDZ | 8.53 | 10.21 | 10.86 | 12.06 |
| DALTON aug-cc-pVQZ | 8.54 | 10.21 | 10.81 | 11.54 |
| DALTON aug-cc-pV5Z | 8.54 | 10.21 | 10.80 | 11.35 |
| DALTON d-aug-cc-pVQZ | 8.54 | 10.20 | 10.77 | 11.12 |
| **MADNESS (k6 → k10)** | **8.54** | **10.20** | **10.77** | **11.11** |

MADNESS is converged (its k6/k8/k10 agree to ~0.003 eV) and matches DALTON's best
basis; the diffuse root 4 shows that single augmentation is short of the limit by
up to ~0.9 eV even at 5Z, while double augmentation reaches it.

### DALTON warm-start (seeding)

The excited-state solve can be warm-started from a converged DALTON calculation
(its CIS/RPA eigenvectors projected onto the MRA grid). Preliminary, water:

| start | iterations to converge |
|---|---|
| standard `solid_harmonics` guess (TDA) | 18 |
| DALTON seed (TDA) | **6** |
| standard guess, Full/RPA | 28 |
| DALTON seed, Full/RPA | **8** |

Two benefits, both observed: fewer iterations (≈3×), and **correct root
selection** — the seed steers the solver onto the states DALTON found, recovering
a root the bare guess skipped. A near-converged seed also lets the solve **start
directly at the production resolution** and skip the coarse warmup protocol level entirely,
which is the fastest route overall. This is the same warm-start the two-photon
property relies on.

## Run it

```text
dft
    xc        hf
    protocol  [1e-4, 1e-6]
end
response
    excited.enable      true
    excited.num_states  4          # number of roots
    excited.tda         false      # false = Full/RPA (default); true = TDA
end
```

`madqc --wf=response <deck>`; roots and transition properties land in
`results.json` under `excited_states`, one item per `root`. Full recipe:
[`madqc/RESPONSE_PROPERTIES.md`](../../../madqc/RESPONSE_PROPERTIES.md). Seeding
from DALTON uses `seed dalton` in the response block (with `dalton.dir`), or the
`seed_from_dalton` tool plus `seed dalton`; a tool-written seed is used only when
the response `seed` names its source.

## Under the hood

The ES solver runs an oversampled TDA warmup to seed the roots, then iterates the
response eigenvalue problem with KAIN on the resolution ladder, locking converged
roots. The initial guess is `solid_harmonics` by default, or a projected DALTON
eigenvector bundle when seeding. Parallel/subworld execution across roots:
[`parallelism.md`](parallelism.md).

## Kinetic trace diagnostics

Native `roots.json` and the aggregate excited-state bundle include
`kinetic_history`. Each row measures one root at `solver_step_output`, after
that solver step returns. It records all stored alpha/beta and X/Y function
contributions and their positive, unweighted sum. Units are
`hartree_times_response_amplitude_scale_squared`; amplitudes are measured as
stored without rescaling. This quantity is separate from excitation energy,
physical total energy, and the signed RPA normalization.

A unitary rotation within a root's fixed function collection preserves its
trace. Mixing different roots, or a nonunitary RPA transformation, need not
preserve an individual root's trace. The retained root indices are bookkeeping
labels (a bookkeeping index of `-1` means no label had been assigned at the
sample), so `delta_kinetic_energy` is explicitly unavailable with reason
`state_correspondence_unvalidated`. These records add no convergence gate or
threshold and do not establish state following or excited-state gradients.

Locked roots receive fresh kinetic measurements; their carried density/BSH
residuals are not relabeled as fresh measurements. Historical slots remain the
slots at measurement time even after final sorting. Restart preserves records
with their originating bundle directory; a changed root inventory starts a new
history. Native bundles currently lack named reference-generation binding,
which is recorded explicitly as unavailable. Aggregate/component consistency,
model, shell, and root-count validation occur before loading archived roots.

## References

- MADNESS linear-response / excited-state literature. *(full citations to add)*
- Companion: [two-photon absorption](two_photon_absorption.md),
  [polarizability](polarizability.md).
