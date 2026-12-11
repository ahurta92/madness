# Parallelism & subworlds

How molresponse scales a response calculation across MPI ranks and nodes. This is
a design/architecture reference; the recipes for launching runs are in
[`madqc/RESPONSE_PROPERTIES.md`](../../../madqc/RESPONSE_PROPERTIES.md).

## The shape of the problem

A response calculation is **embarrassingly parallel across independent solves**:
different excited-state roots, different perturbation directions, and different
frequencies are almost entirely independent of one another. Each *individual*
solve, by contrast, is a sequence of MRA operations (BSH applications, the
two-electron kernel) that MADNESS already threads within a World.

The key measured finding that sets the architecture: **spreading one solve across
more ranks walls quickly.** Taking a single excited-state bundle from 8 → 32 ranks
made the per-iteration cost *worse* (≈18% parallel efficiency) — the intra-solve
work does not strong-scale past a node. So the design does the opposite: **one
solve per World, many Worlds**, and parallelizes over the independent work items.

## The two-axis decomposition

1. **Within a World** — the existing MADNESS thread pool + rank set runs a single
   solve (one root, or one perturbation@frequency). This is where BSH/exchange
   threading lives; it is left as-is.
2. **Across Worlds** — the independent solves of a pass (the driven states and
   second-order sources at one protocol level) are distributed over
   **subworlds**. Before the pass starts, every rank computes the same
   assignment of each state to one subworld, balanced by expected cost: the
   state's wall time at the previous level once every state of the pass has
   one, else an estimate from the charge of its displaced atom (a dipole state
   costs 1, a displacement state the square root of the atom's nuclear
   charge). The states are placed most expensive first, each on the subworld
   with the least expected work so far, and each subworld solves its own
   states in that order, each to its end at that level. Nothing is handed out
   while the pass runs: a subworld that finishes early waits for the others,
   and the pass reports its busy fraction. A queue from which subworlds take
   the next state as they free up is a possible later design.

This is the same MacroTask machinery the exchange operator already uses, applied
one level up — at the granularity of whole response solves.

## Subworlds and the ground state

Two pools exist (`solvers/node_subworlds.hpp`):

- **Per-node pool** (deck `subworlds P`, small systems): the universe is grouped
  by host (hostname-based, PMIx-safe), each host is cut into P contiguous rank
  blocks, and the pool is right-sized per wave to
  `clamp(ceil(items/nodes), 1, min(P, ranks_per_node))` so no subworld sits idle
  in the universe collective. A subworld never spans a node here.
- **Universe pool** (deck `subworld_ranks R`, large systems, 2026-09-10): the
  universe is cut into `G = clamp(min(items, ranks/R), 1, ranks)` contiguous
  blocks in host-ordered rank enumeration; blocks are whole nodes whenever
  `ranks/G` is a multiple of `ranks_per_node` and may span nodes. Use it when one
  SCF of the system needs several nodes (300 MOs ≈ 6–8 nodes × 8 ranks ⇒ R=48–64):
  each response state then has the same footprint as the ground-state solve. R
  is a minimum — with fewer items than `ranks/R` the blocks grow. `R>0` takes
  precedence over `subworlds`. The fan-out banner prints `nodes_per_subworld`.

In both pools a subworld is a node, a sub-node group, or a block of whole nodes.
Two MADNESS realities shape this:

- **There is no shared-memory Function storage.** A subworld cannot point at
  another World's coefficient data; MADNESS has intra-node *communicators* but not
  shared coefficient *memory*.
- **A subworld must be given its data by copy-in.** The **Cloud**
  (`cloud.h`) serializes Functions across the World boundary
  (`store`/`load`), which is how the ground state reaches each subworld.

So the ground state is **Cloud-copied into each node-subworld once** and left
distributed there for every work item that subworld processes — the practical
substitute for the (impossible) single shared copy, and far cheaper than
replicating it per task.

## Status

| capability | status |
|---|---|
| MacroTask exchange (within-solve two-electron fan-out) | ✅ in use |
| node-aligned subworld creation (`Split_type` SHARED) | ✅ |
| Ground state into subworlds (archive reload per subworld; Cloud copy-in is future work) | ✅ |
| FD state-parallel (perturbation × frequency across subworlds) | ✅ Stable (`--fd-subworlds=P`) |
| ES root-parallel across subworlds | 🚧 design complete, incremental |

Single-World runs (one rank set, threaded) are always available and are the
default for small systems; the subworld fan-out is the path for many-root /
many-frequency / large-system runs across nodes.

## Notes on launching

Launch multi-node runs with `mpirun`. Measured on SeaWulf's Xeon Max nodes on
2026-12-11 with OpenMPI 5.0.2: `mpirun` starts the right number of processes at
2, 8, 16 and 48 ranks per node. `srun --mpi=pmix` works with 2 ranks per node
and fails at 3 or more; that 2-rank limit belongs to `srun --mpi=pmix`, not to
the node. `srun` with `--mpi=pmi2`, `--mpi=none` or the default starts separate
single-process runs. A single rank with threads (no
launcher) is the simplest mode and exercises the within-World path only. See the
cluster workflow notes in
[`madqc/SEAWULF_INTERACTIVE_WORKFLOW.md`](../../../madqc/SEAWULF_INTERACTIVE_WORKFLOW.md).
