# HDF5 and saved states

Saved states (the ground state and the response states in a run folder's
`states/`) are written in the native MADNESS archive. HDF5 is planned as a
second backend of the saved-state layer and is not available yet.

Both input keys that asked for it are refused at input:

- `backend hdf5` in the `io` block, for every `--wf=scf` and `--wf=response`
  run: `shared SCF checkpoints require native archives`. `native` is the only
  supported value.
- `hdf5` in the `response` block: retired, with a message that names the
  reason.

[KNOWN_ISSUES.md](KNOWN_ISSUES.md), "Saved states in HDF5 are not available",
says why and what to try first.

## What works with HDF5

A build configured with `-DMADNESS_ENABLE_HDF5=ON` (default OFF) has tools that
read and write single functions as `.mad.h5` files. None of them reads or
writes a saved state:

- `seed_es_from_hdf5` builds an excited-state seed in
  `<run>/seeds/response/` from functions in `.mad.h5` files; the response
  starts from it with `seed pymra_hdf5`.
- `dump_mra_trees --coeffs` exports function coefficients as `.mad.h5`.
