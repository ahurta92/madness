#pragma once

/// \file GroundStart.h
/// \brief where a ground state starts: its saved state, a named seed, or the guess
///
/// Three kinds of starting functions, kept apart everywhere:
///  - a **saved state**: functions MADNESS solved and saved in the ground-state
///    node (`states/ground_state/`); starting from it is a restart;
///  - a **seed**: functions that come from somewhere else (a Dalton or NWChem
///    calculation, or a MADNESS restart file of another run), used only when the
///    input names it with `seed`;
///  - the **guess**: the atomic guess MADNESS builds itself when it has neither.
///
/// The rule: the saved state, unless `restart none`; else the named seed; else
/// the guess. Nothing else is read: a loose `<prefix>.restartdata` in the run
/// folder is not a seed unless `seed file` names it.
///
/// Pure functions only (no filesystem, MPI or MRA), so the decision and the
/// input checks are unit-tested line by line (test_ground_start.cc).

#include <stdexcept>
#include <string>
#include <vector>

namespace madness {

/// the `seed` key: where seed functions come from
enum class SeedKind { none, dalton, nwchem, file };

inline std::vector<std::string> seed_kind_names() { return {"none", "dalton", "nwchem", "file"}; }

inline std::string to_string(const SeedKind s) {
    switch (s) {
        case SeedKind::dalton: return "dalton";
        case SeedKind::nwchem: return "nwchem";
        case SeedKind::file:   return "file";
        default:               return "none";
    }
}

inline SeedKind seed_kind_from_string(const std::string& s) {
    if (s == "none") return SeedKind::none;
    if (s == "dalton") return SeedKind::dalton;
    if (s == "nwchem") return SeedKind::nwchem;
    if (s == "file") return SeedKind::file;
    throw std::invalid_argument("unknown seed: " + s + " (one of none, dalton, nwchem, file)");
}

/// the `restart` key: what to do with the saved state
enum class SavedStateUse {
    automatic,   ///< "auto": use the saved state if there is one
    none,        ///< ignore the saved state
    read_only,   ///< use the saved state without iterating; an error if there is none
};

inline std::vector<std::string> saved_state_use_names() { return {"auto", "none", "read_only"}; }

/// The migration message for a retired `restart` value, or an empty string for
/// a current one.
inline std::string retired_restart_value(const std::string& value) {
    if (value == "nwchem")
        return "`restart nwchem` has been retired: use `seed nwchem` (with `nwfile`)";
    if (value == "ao")
        return "`restart ao` has been retired: use `seed file` with `seed_file <prefix>.restartaodata`";
    if (value == "iterate")
        return "`restart iterate` has been retired: `restart auto` (the default) continues from the saved "
               "state; a restart file of another run is named with `seed file` and `seed_file`";
    return {};
}

inline SavedStateUse saved_state_use_from_string(const std::string& s) {
    if (s == "auto") return SavedStateUse::automatic;
    if (s == "none") return SavedStateUse::none;
    if (s == "read_only") return SavedStateUse::read_only;
    if (const auto retired = retired_restart_value(s); !retired.empty()) throw std::invalid_argument(retired);
    throw std::invalid_argument("unknown restart: " + s + " (one of auto, none, read_only)");
}

enum class GroundStartSource { saved_state, seed, guess };

inline std::string to_string(const GroundStartSource s) {
    switch (s) {
        case GroundStartSource::saved_state: return "saved state";
        case GroundStartSource::seed:        return "seed";
        default:                             return "guess";
    }
}

/// the decision: one source and whether the saved state was set aside
struct GroundStart {
    GroundStartSource source = GroundStartSource::guess;
    SeedKind seed = SeedKind::none;   ///< the seed read, when source is seed
    bool iterate = true;              ///< false only for read_only
    bool saved_state_ignored = false; ///< a saved state exists and `restart none` sets it aside
};

/// Where the ground state starts. Throws for `restart read_only` without a
/// saved state.
inline GroundStart decide_ground_start(const SavedStateUse restart, const SeedKind seed,
                                       const bool saved_state_exists) {
    GroundStart start;
    if (restart == SavedStateUse::read_only) {
        if (!saved_state_exists) throw std::invalid_argument("restart read_only: there is no saved state");
        start.source = GroundStartSource::saved_state;
        start.iterate = false;
        return start;
    }
    if (saved_state_exists && restart == SavedStateUse::automatic) {
        start.source = GroundStartSource::saved_state;
        return start;
    }
    start.saved_state_ignored = saved_state_exists;
    if (seed != SeedKind::none) {
        start.source = GroundStartSource::seed;
        start.seed = seed;
    }
    return start;
}

/// What the input says about seeds, across the blocks that hold it.
struct SeedInput {
    std::string ground_seed = "none";     ///< dft `seed`
    std::string nwfile = "none";          ///< dft `nwfile`
    std::string seed_file;                ///< dft `seed_file`
    std::string io_dalton_dir;            ///< io `dalton.dir`
    std::string response_seed = "none";   ///< response `seed`
    std::string response_dalton_dir;      ///< retired response alias (step 6.4); madqc passes it empty
};

/// The input error, or an empty string. A seed needs its location key, and a
/// location key needs a `seed` that names it: a seed is never used because a
/// path happened to be set.
inline std::string seed_input_error(const SeedInput& in) {
    const bool dalton_dir = !in.io_dalton_dir.empty() || !in.response_dalton_dir.empty();
    const bool ground_dalton = in.ground_seed == "dalton", response_dalton = in.response_seed == "dalton";
    if (ground_dalton && !dalton_dir)
        return "`seed dalton` needs `dalton.dir` (in the io block): the folder of the Dalton calculation";
    if (in.ground_seed == "nwchem" && (in.nwfile.empty() || in.nwfile == "none"))
        return "`seed nwchem` needs `nwfile`: the base name of the NWChem output files";
    if (in.ground_seed == "file" && in.seed_file.empty())
        return "`seed file` needs `seed_file`: the path of a MADNESS restart file";
    if (response_dalton && !dalton_dir)
        return "response `seed dalton` needs `dalton.dir` (in the io block): the folder of the Dalton calculation";
    if (!in.nwfile.empty() && in.nwfile != "none" && in.ground_seed != "nwchem")
        return "`nwfile` is set but no seed names it: add `seed nwchem` to the dft block";
    if (!in.seed_file.empty() && in.ground_seed != "file")
        return "`seed_file` is set but no seed names it: add `seed file` to the dft block";
    if (dalton_dir && !ground_dalton && !response_dalton)
        return "`dalton.dir` is set but no seed names it: add `seed dalton` to the dft block (ground state), "
               "the response block (response states), or both";
    return {};
}

} // namespace madness
