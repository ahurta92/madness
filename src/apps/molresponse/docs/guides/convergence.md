# Convergence: gates, floors, the plateau detector, and what a residual buys

These are legacy solver and experimental-method notes. The current shared SCF
and driven-alpha input/output contract is documented in
[the madqc README](../../../madqc/README.md). Public `stall.*`, `progress.*`,
`accuracy.*`, and diagnostic stage-iteration overrides have been retired; the
internal algorithms described below are not additional accepted madqc inputs.

Under madqc, with `tau` the level's threshold and `finest` the smallest
threshold in the protocol list, an unwritten driven-state target is
`100 * finest`, raised to the floor `5 * tau` at a level that is not the final
one (`5e-4` then `1e-4` on `[1e-4, 1e-6]`); an excited state's is
`5 * max(tau, 100 * finest)` at every level, the old engine check.
Since step 8.10 a madqc driven state's BSH residual is relative to the size of
the response, `sqrt(sum ||r_i||^2) / sqrt(sum ||x_i||^2)` over all its stored
functions (the combined residual alone when the combined norm is below the
level's threshold: "no response"), and the density change is absolute; both
are judged `value <= T`, with no `1 +` term. The legacy gates below are not
what madqc judges. A driven state takes at most `freq.intermediate_maxiter`
iterations (default 15) at a level that is not the final one.

How a molresponse solve decides it is done, what the reported residual means for
the property, and the knobs that control it. Companion to
[`polarizability.md`](polarizability.md) and [`excited_states.md`](excited_states.md);
the derivations are in the release report (`madness-workspace/reports/2026-09-09_release_report`,
section "Numerical analysis").

## Gates

`ConvergencePolicy` (`solvers/convergence_policy.hpp`) resolves, at each protocol
protocol level with wavelet threshold `thresh`,

```
dconv          = max(thresh, dconv_user)
bsh_target     = 5 * dconv        # FD: ||x_new - x_old|| per channel
density_target = 5 * dconv        # FD and ES: ||rho_new - rho_old||
omega_target   = 5 * dconv        # ES: |omega_new - omega_old| per root
rtol           = 5 * dconv        # FD: relative coefficient, also protocol-floored
```

FD requires at least two steps and, for every channel,
`bsh <= bsh_target + rtol * response_norm` and
`density_change <= density_target + rtol * density_norm`. The response norm is
the combined norm after KAIN; the density norm belongs to the step's input.
ES requires at least two steps, with every root's density change **and** eigenvalue
step below target — the amplitude residual is printed but not gated, because
it jitters in near-degenerate directions long after ω (a second-order quantity)
has settled.

`dconv_user` comes from the deck's `response { dconv }`. When the deck does not
set it, `ParameterManager::set_derived_values` derives `100 * thresh` of the finest
protocol level (gate `500 * thresh`), and `maxiter` follows the dft block.

## The residual floor

Within a protocol level the BSH residual does not go to zero. Measured on the seeded
closeout legs (H2O, LiH, C2H4; static and ω = 0.1 dipole perturbations):

| protocol level        | BSH residual floor | density residual |
|-------------|--------------------|------------------|
| 1e-6 / k8   | 2–6e-5             | keeps falling    |
| 1e-8 / k10  | 4–8e-6             | to ~1e-7         |

A `dconv` whose gate lies below the floor is never met (the first 1e-8 closeout
attempt with `dconv = thresh`, gate 5e-8, ran every leg to the 60-iteration cap
with a flat residual). Rule of thumb: keep `5 * dconv` at least 3x above the floor
of the protocol level; the derived default satisfies this at both measured protocol levels.

The floor is 20–60x thresh at 1e-6/k8 and 400–800x at 1e-8/k10; the two-point
exponent is 0.42 (≈ "√thresh"), a fit through two points that also differ in k,
not a derived law. The experiment that isolates the mechanism (thresh sweep at
fixed k, k sweep at fixed thresh, tightened operator/product tolerances) is
described in the report.

## Plateau detector (retired public controls)

The dormant implementation retains a zero `stall.window` and a `stall.ratio`
of 0.1 internally. Neither is an accepted response input. In the earlier
experiment, a nonzero window enabled the excited-state detector; driven legs
had none. When enabled programmatically, each iteration appended the
normalised gate distance

```
FD: g = max_c max(bsh_c / bsh_target, drho_c / density_target)
ES: g = max_s max(drho_s / density_target, |dw_s| / omega_target)   (active roots)
```

to a per-protocol-level history (reset when thresh changes). When `g > 1` and
`g_now > (1 - ratio) * g_{now - window}` the solve is **stalled**: `step()` sets
`State::stalled`, `converged()` returns true so the loop exits, the log prints
`[STALL] iter N: ...` and `Stopped at iter N (stalled ...)`, and the metadata entry
carries `"stalled": true`. The verdict is unchanged with respect to running to the
cap: FD applies the same best-effort acceptance as maxiter (`--accept-at-maxiter`,
metadata `accepted: true`, log `ACCEPTED best-effort @ stall`); ES reports the
bundle as not converged. `stall.window 0` (the default) disables the detector. The
`[STALL]` line gives each quantity now and how it moved over the window
(`rising`, `flat` or `falling slowly`): the test fires on anything that did not
fall by `ratio`, which includes a quantity that rose. An iteration
without a measurable |dw| records +inf, which never counts as a stall, so a cold
ES start cannot trip it.

ES also keeps the two tracks **per root** (`drho_s / density_target`,
`|dw_s| / omega_target`, one history per slot). The max above misses the usual
way a single root gets stuck: its |dw| converges first (second order) while its
density change sits flat above target. The |dw| track then reads "met" for every
root, and a met track withholds the solve-level verdict, so the solve would run
to maxiter. A root is **plateaued** when it has at least one unmet track and
every unmet track is flat by the same window/ratio test (a met track does not
block it). The ES solve also stalls when at least one active root has plateaued
and every other active root is converged or plateaued, so no root is still
making progress. The log prints `[STALL] iter N: no active root is still
improving` with the stuck roots, and each root entry in the bundle metadata
carries `"stalled"`. This only adds an exit: a solve the max test would stop is
stopped as before, and a converging solve is unaffected.

## What the residual means for a property

With `r_B` the absolute BSH residual and `theta = v - W x` the BSH source (the
quantity applied to the Green's function each iteration). madqc reports the
relative residual `r_B / ||x||`; multiply it by the response norm (the
combined norm in the node history) to use the bounds below:

- Plain estimate `alpha = c <v|x>`: the error is **linear**,
  `|delta alpha| <= |c| ||theta|| ||r_B||`, with `||theta||` a few atomic units for
  the closeout legs. At the 1e-6 floor this is ≲ 2e-4 au on H2O's alpha ≈ 9, an
  order of magnitude below the 0.04 % agreement with the DALTON reference.
- Every property assembled from first-order vectors without a stationary
  functional (β and Raman via the 2n+1 contraction, 2PA via the single residue)
  inherits the same linear law per leg. The 0.6–5 % MADNESS–DALTON differences of
  the 2PA tables are therefore not iteration error.
- The stationary functional `J[x] = 2<v|x> - <x|(A - ω)|x>` has a **quadratic**
  error and can be evaluated one iteration late for free:
  `J[x_{n+1}] = <v|x_{n+1}> + <theta_{n+1} - theta_n | x_{n+1}>` (raw BSH output).
  This is the planned property-based stopping criterion.

The FD solver prints the source overlap `<v|x>` of each channel per iteration
(Verbose banner, `print_final`, and the convergence CSV columns
`property, gate, stalled`) so the linear law can be checked against a run's log.
