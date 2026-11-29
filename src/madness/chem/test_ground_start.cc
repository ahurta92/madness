// Where a ground state starts, and the seed input checks (GroundStart.h).
// Pure: every row of the rule's table, read_only with and without a saved
// state, each input error and each retired `restart` value.
#include <madness/chem/GroundStart.h>
#include <algorithm>
#include <iostream>
#include <string>

using namespace madness;
namespace {
int failures = 0;
void check(const bool ok, const std::string& what) {
    std::cout << (ok ? "pass  " : "FAIL  ") << what << '\n';
    if (!ok) ++failures;
}
std::string thrown(auto action) {
    try { action(); } catch (const std::exception& e) { return e.what(); }
    return {};
}
bool has(const std::string& text, const std::string& part) { return text.find(part) != std::string::npos; }
} // namespace

int main() {
    using S = GroundStartSource;
    const auto A = SavedStateUse::automatic, N = SavedStateUse::none, R = SavedStateUse::read_only;
    // The table of the rule: input, saved state exists, starts from.
    struct Row { const char* name; SavedStateUse restart; SeedKind seed; bool saved; S source; bool ignored; };
    for (const Row& r : {
             Row{"defaults, no saved state: guess", A, SeedKind::none, false, S::guess, false},
             Row{"defaults, saved state: saved state", A, SeedKind::none, true, S::saved_state, false},
             Row{"seed dalton, no saved state: Dalton seed", A, SeedKind::dalton, false, S::seed, false},
             Row{"seed dalton, saved state: saved state (a restart wins)", A, SeedKind::dalton, true, S::saved_state, false},
             Row{"restart none, saved state: guess", N, SeedKind::none, true, S::guess, true},
             Row{"restart none + seed dalton, saved state: Dalton seed", N, SeedKind::dalton, true, S::seed, true},
             Row{"restart none, no saved state: guess", N, SeedKind::none, false, S::guess, false},
             Row{"seed nwchem, no saved state: NWChem seed", A, SeedKind::nwchem, false, S::seed, false},
             Row{"seed file, no saved state: file seed", A, SeedKind::file, false, S::seed, false},
             Row{"seed file, saved state: saved state", A, SeedKind::file, true, S::saved_state, false}}) {
        const auto start = decide_ground_start(r.restart, r.seed, r.saved);
        check(start.source == r.source && start.saved_state_ignored == r.ignored && start.iterate &&
                  (r.source != S::seed || start.seed == r.seed),
              std::string("U1 ") + r.name);
    }
    {
        const auto start = decide_ground_start(R, SeedKind::none, true);
        check(start.source == S::saved_state && !start.iterate, "U1 read_only, saved state: saved state, no iterations");
        check(decide_ground_start(R, SeedKind::dalton, true).source == S::saved_state,
              "U1 read_only + seed dalton, saved state: saved state");
        check(has(thrown([&] { decide_ground_start(R, SeedKind::none, false); }), "no saved state"),
              "U1 read_only, no saved state: error");
        check(has(thrown([&] { decide_ground_start(R, SeedKind::dalton, false); }), "no saved state"),
              "U1 read_only + seed dalton, no saved state: error (read_only never reads a seed)");
    }

    // U2: each input error names the missing key or the seed to add.
    const auto error = [](const SeedInput& in) { return seed_input_error(in); };
    check(error({}).empty(), "U2 defaults: no error");
    check(has(error({.ground_seed = "dalton"}), "`seed dalton` needs `dalton.dir`"), "U2 seed dalton without dalton.dir");
    check(has(error({.ground_seed = "nwchem"}), "`seed nwchem` needs `nwfile`"), "U2 seed nwchem without nwfile");
    check(has(error({.ground_seed = "file"}), "`seed file` needs `seed_file`"), "U2 seed file without seed_file");
    check(has(error({.response_seed = "dalton"}), "response `seed dalton` needs `dalton.dir`"),
          "U2 response seed dalton without dalton.dir");
    check(has(error({.io_dalton_dir = "/d"}), "add `seed dalton`"), "U2 io dalton.dir without seed dalton");
    check(has(error({.response_dalton_dir = "/d"}), "add `seed dalton`"), "U2 response dalton.dir without seed dalton");
    check(has(error({.nwfile = "h2o"}), "add `seed nwchem`"), "U2 nwfile without seed nwchem");
    check(has(error({.seed_file = "/x.restartdata"}), "add `seed file`"), "U2 seed_file without seed file");
    check(has(error({.ground_seed = "dalton", .seed_file = "/x.restartdata", .io_dalton_dir = "/d"}),
              "add `seed file`"), "U2 seed_file beside seed dalton");
    check(error({.ground_seed = "dalton", .io_dalton_dir = "/d"}).empty(), "U2 seed dalton + io dalton.dir: accepted");
    check(error({.io_dalton_dir = "/d", .response_seed = "dalton"}).empty(),
          "U2 response seed dalton + io dalton.dir: accepted");
    check(error({.ground_seed = "dalton", .response_dalton_dir = "/d"}).empty(),
          "U2 seed dalton + response dalton.dir (the alias): accepted");
    check(error({.response_seed = "pymra_hdf5"}).empty(),
          "U2 response seed pymra_hdf5: accepted (the tool writes into the run folder)");
    check(has(error({.io_dalton_dir = "/d", .response_seed = "pymra_hdf5"}), "add `seed dalton`"),
          "U2 response seed pymra_hdf5 + dalton.dir: dalton.dir still needs seed dalton");
    check(error({.ground_seed = "nwchem", .nwfile = "h2o"}).empty(), "U2 seed nwchem + nwfile: accepted");
    check(error({.ground_seed = "file", .seed_file = "/x.restartdata"}).empty(), "U2 seed file + seed_file: accepted");

    // U2: each retired `restart` value names its replacement.
    check(has(retired_restart_value("nwchem"), "use `seed nwchem`"), "U2 restart nwchem names seed nwchem");
    check(has(retired_restart_value("ao"), "use `seed file`") && has(retired_restart_value("ao"), "seed_file"),
          "U2 restart ao names seed file and seed_file");
    check(has(retired_restart_value("iterate"), "`restart auto`"), "U2 restart iterate names restart auto");
    for (const auto* current : {"auto", "none", "read_only"})
        check(retired_restart_value(current).empty() &&
                  saved_state_use_names().end() != std::find(saved_state_use_names().begin(),
                                                             saved_state_use_names().end(), current),
              std::string("U2 restart ") + current + " is current");
    check(has(thrown([] { saved_state_use_from_string("ao"); }), "use `seed file`"),
          "U2 parsing a retired restart value throws its message");
    check(has(thrown([] { seed_kind_from_string("guess"); }), "unknown seed"), "U2 an unknown seed is refused");
    for (const auto& name : seed_kind_names())
        check(to_string(seed_kind_from_string(name)) == name, "U2 seed " + name + " round trip");

    std::cout << (failures ? "test_ground_start FAILED\n" : "test_ground_start passed\n");
    return failures ? 1 : 0;
}
