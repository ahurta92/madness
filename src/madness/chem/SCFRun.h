#pragma once
#include <madness/chem/SCFInput.h>
#include <madness/chem/IterationMetrics.h>
#include <madness/chem/molecule.h>
#include <madness/tensor/tensor.h>
#include <nlohmann/json.hpp>
#include <optional>
#include <string>
#include <vector>

namespace madness {
class SCF;
std::filesystem::path scf_checkpoint_directory(const SCF& scf);

/// The orbitals a geometry optimization carries from one geometry to the next:
/// the ground state saved at the previous geometry, as its projections on the
/// minimal AO basis there. At the next geometry they are re-expanded in the AO
/// basis centred on the moved atoms (as upstream MADNESS seeds each new geometry
/// from its restartaodata), and the ground state starts from them as a seed of
/// kind `previous_geometry`. Kept in memory; nothing is written.
struct PreviousGeometrySeed {
    int geometry = 0;  ///< the geometry (1-based) they were solved at
    Molecule molecule; ///< that geometry
    Tensor<double> alpha_projections, beta_projections; ///< <ao|mo>, AO x MO
    Tensor<double> aeps, aocc, beps, bocc;
    std::vector<int> aset, bset;
};

/// Collective. The seed for the next geometry, from the ground state this SCF
/// solved and saved at `geometry`; an error unless its saved state is that
/// geometry's.
PreviousGeometrySeed previous_geometry_seed(World& world, SCF& scf, int geometry);

/// Shared electronic execution for workflow and standalone SCF callers.
/// With `previous_geometry`, the ground state starts from that seed and its
/// saved state (of the previous geometry) is replaced; the seed must have the
/// same atoms in the same order. `updates`, when given, receives the number of
/// ground-state updates this call made (0 for a reused state).
/// `optimization`, when given, is the record of the geometry optimization this
/// ground state belongs to; every save writes it into the node description
/// (`details.optimization`), so a restart finds where the optimization stands.
double run_scf(World& world, SCF& scf, const PreviousGeometrySeed* previous_geometry = nullptr,
               std::size_t* updates = nullptr, const nlohmann::json* optimization = nullptr);

/// A ground state saved during a geometry optimization: the record it was
/// saved with (`details.optimization` of the node description: `start`, the
/// input geometry the optimization started from, as Molecule::electronic_settings
/// gives its atoms; `geometry`, the number of geometries the optimization has
/// solved, this one included; `step`, the optimizer step a continuation
/// starts at here; `previous_step`, that step's predecessor, absent at step 0)
/// and the geometry it was solved at, which is the optimization's current
/// geometry. No converged flag: a restart evaluates the gradient here again,
/// and the optimizer judges.
struct SavedOptimization {
    nlohmann::json record;
    Molecule molecule;
};

/// Collective. The run folder's saved ground state, when it was saved during
/// a geometry optimization; nothing otherwise.
std::optional<SavedOptimization> saved_optimization(World& world, const std::filesystem::path& root);

/// Collective. The saved states of other kinds than the ground state in a run
/// folder (`states/virtuals`, each `states/response/<name>`), by folder.
std::vector<std::string> saved_states_of_other_kinds(World& world, const std::filesystem::path& root);

/// Collective. Why a geometry optimization of `input` may not start in this
/// run folder, or empty: its ground state was saved at the final geometry of an
/// earlier optimization (a `previous_geometry` seed) and `input` is not that
/// geometry.
std::string optimization_start_refusal(World& world, const std::filesystem::path& root, const Molecule& input);
/// Not available in this version: it returns as a loop over a run's node descriptions.
void inspect_scf(World& world, const std::filesystem::path& root,
                 const CalculationParameters& plotting);
/// The orbital archive of a run's saved ground-state (or virtuals) node.
std::filesystem::path scf_checkpoint_archive(World& world, const std::filesystem::path& root,
                                             bool frozen);
std::filesystem::path scf_checkpoint_archive(World& world, const SCF& scf);
/// A completed ground state as later calculations see it: where its orbital
/// archive is, the level it was saved at, and an identity (its settings, that
/// level and its save time) that changes whenever it is saved again.
struct GroundReference {
    std::filesystem::path archive;
    iteration::Protocol protocol;
    nlohmann::json identity;
};
GroundReference scf_ground_reference(World& world, const SCF& scf);
/// Collective. Add the dipole, the gradient and the populations, each when it
/// was computed (not empty), to the ground-state entry of results.json that
/// run_scf wrote.
void report_scf_properties(World& world, const SCF& scf, const Tensor<double>& dipole,
                           const Tensor<double>& gradient, const nlohmann::json& populations);
/// Collective: whether the run holds a saved ground-state node.
bool has_saved_ground_state(World& world, const std::filesystem::path& root);
void require_scf_restart(World& world, const std::filesystem::path& root);
}
