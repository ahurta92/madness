# Remaining response inputs after this cleanup

Retired public inputs (rejected and omitted from listings): accuracy.*, convergence.use_default_criteria, progress.*, stall.*, seed.es_warmup, excited.guess_max_iter, dconv. Removed in step 6.2 (now unknown keys): diagnostic.iterations_per_rung, seed.start_rung. Retired in step 6.2 because nothing read them or they had no effect: prefix, fock_json_file, archive, nwchem, nwchem_dir, maxsub (use freq.maxsub or excited.maxsub), xc, hfexalg, deriv, dft_deriv, localize (the response uses the dft block's), engine, step_restrict, beta.shg, beta.all_triplets, state_parallel*, force_retry_removed_frequencies, excited.owner_group; and print_level (the run's `verbosity` is in the io block). Inactive internal fields remain for private legacy kernel harnesses. Ordinary madqc response uses the shared controller.

| Remaining group | Why still present / next decision |
| --- | --- |
| convergence.* | Shared criteria/tolerances for all response states; provisional absolute defaults are documented in the response README. |
| protocol | Added in step 6.3: the response's own protocol list. Omitted, the response climbs the dft block's list. Written, it must be a subset of the dft list in order, ending at the same last level (input error otherwise). It replaces the retired `seed.start_rung`, for any response run, not only seeded ones. |
| excited.guess, excited.guess_basis, excited.maxsub, freq.maxsub | Retained guess selection and KAIN controls (excited.maxsub, default 8, and freq.maxsub, default 5: the largest number of previous iterates the KAIN solver keeps). Cold guesses select from the existing larger Ritz trial space; no BSH/KAIN warmup updates. The old guess iteration budget is retired. |
| freq.* / excited.* iteration settings | Step 6.4: `maxiter`, `kain`, `maxsub`, `maxrotn` and `kain_start_residual` for each solver. The shared `maxiter`, `kain`, `kain.min_residual` and `maxrotn` are retired, and the response no longer copies the dft `maxiter`. |
| hdf5 | Retired in step 6.4: every response run that set it was refused (shared checkpoints are native archives). |
| subworlds/subworld_ranks | The scheduling interface (state_parallel* had no reader and is retired). Shared native sessions now follow participating Worlds. |
| dalton.es_y, dalton.freq_tol | Active Dalton import settings (step 6.4: renamed from seed.es_y and seed.freq_tol; the response `dalton.dir` alias is retired, the io block's is the only one). |

Layout update, November 20: SCF/response single-point stores now live at the run
root, with separate analysis directories; see the
[current layout](../../src/apps/madqc/README.md#current-run-directory). Generations
still serve exact input bindings, atomic publication and retention of live
sources; attempts separate result source maps and iteration comparisons. Neither
is a scientific accuracy criterion. The layout migration did not change those
internal records or archive retention. A further simplification would need to
preserve dependency invalidation and atomic replacement.
