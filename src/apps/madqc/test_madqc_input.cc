// madqc input rules: the run-wide `verbosity` key and the keys madqc retires
// in every block, the keys retired because they do nothing, unknown keys
// as errors, the response block's own `protocol` list, and pseudopotentials
// (ground state only). Parse only;
// nothing is computed. `test_madqc_input --parse <wf> <deck> [<wf> <deck> ...]`
// parses decks the way madqc does, without running them.
#include <madness/chem/ParameterManager.hpp>
#include <madness/chem/IterationOutput.h>
#include "WorkflowInput.h"

#include <filesystem>
#include <fstream>
#include <functional>
#include <optional>
#include <tuple>
#include <string>

using namespace madness;
namespace fs = std::filesystem;
namespace it = madness::iteration;

namespace {
int failures = 0;

void check(bool condition, const std::string& message) {
    if (!condition) {
        ++failures;
        std::cerr << "FAILED: " << message << '\n';
    }
}

const char* const molecule_block = "molecule\n  units atomic\n  He 0.0 0.0 0.0\nend\n";

/// Write `text` as the deck and read it the way madqc does.
Params read_deck(World& world, const fs::path& dir, const std::string& text,
                 const std::string& workflow = "scf",
                 const std::pair<std::string, std::string>& cli = {}) {
    const auto deck = dir / "input.in";
    if (world.rank() == 0) std::ofstream(deck) << text;
    world.gop.fence();
    commandlineparser parser;
    parser.set_keyval_keep_case("input", deck.string());
    parser.set_keyval("wf", workflow);
    if (!cli.first.empty()) parser.set_keyval(cli.first, cli.second);
    return {world, parser};
}

/// The error text of reading `text`, or an empty string when it reads.
std::string read_error(World& world, const fs::path& dir, const std::string& text,
                       const std::string& workflow = "scf",
                       const std::pair<std::string, std::string>& cli = {}) {
    try {
        read_deck(world, dir, text, workflow, cli);
    } catch (const std::exception& e) {
        return e.what();
    }
    return {};
}

bool contains(const std::string& text, const std::string& part) { return text.find(part) != std::string::npos; }

/// The parts joined into one string.
std::string cat(std::initializer_list<std::string> parts) {
    std::string out;
    for (const auto& part : parts) out += part;
    return out;
}

void verbosity_cases(World& world, const fs::path& dir) {
    // Unwritten: every block keeps its default, as before.
    {
        const auto pm = read_deck(world, dir, std::string("dft\n  xc hf\nend\n") + molecule_block);
        check(pm.get<IOParameters>().verbosity() == it::Verbosity::detail, "default verbosity is detail");
        check(!pm.get<CalculationParameters>().is_user_defined("print_level") &&
                  pm.get<CalculationParameters>().print_level() == 3,
              "unwritten verbosity leaves the ground state at its default 3");
        check(pm.get<TDHFParameters>().print_level() == 3, "unwritten verbosity leaves cis at its default 3");
    }
    // Written: each name reaches every application as its number.
    for (const auto* name : it::verbosity_names) {
        const auto v = it::verbosity_from_name(name);
        const auto pm = read_deck(world, dir, std::string("io\n  verbosity ") + name + "\nend\n" + molecule_block);
        check(pm.get<IOParameters>().verbosity() == v, std::string("io verbosity ") + name);
        check(pm.get<CalculationParameters>().print_level() == it::print_level(v),
              std::string("ground state gets the number for ") + name);
        check(pm.get<TDHFParameters>().print_level() == it::print_level(v),
              std::string("cis gets the number for ") + name);
    }
    // From the command line too.
    {
        const auto pm = read_deck(world, dir, molecule_block, "scf", {"io", "verbosity=silent"});
        check(pm.get<CalculationParameters>().print_level() == 0, "--io=verbosity=silent reaches the ground state");
    }
    check(contains(read_error(world, dir, std::string("io\n  verbosity loud\nend\n") + molecule_block), "verbosity"),
          "an unknown verbosity is an error");
}

void retired_print_level_cases(World& world, const fs::path& dir) {
    const std::vector<std::pair<int, std::string>> numbers{
        {0, "silent"}, {1, "progress"}, {2, "breakdown"}, {3, "detail"}, {10, "debug"}};
    for (const auto* block : {"dft", "response", "nemo", "oep", "cc2", "tdhf", "pcm", "optimization", "io"}) {
        for (const auto& [number, name] : numbers) {
            const auto text = std::string(block) + "\n  print_level " + std::to_string(number) + "\nend\n" + molecule_block;
            for (const auto* workflow : {"scf", "response", "nemo"}) {
                const auto error = read_error(world, dir, text, workflow);
                check(contains(error, cat({"`print_level` (in the ", block, " block) has been retired"})) &&
                          contains(error, cat({"`verbosity ", name, "`"})),
                      cat({"print_level ", std::to_string(number), " in ", block, " (", workflow,
                           ") names verbosity ", name, "; got: ", error}));
            }
        }
    }
    // A value that is not a number still names the key.
    check(contains(read_error(world, dir, std::string("dft\n  print_level high\nend\n") + molecule_block),
                   "`verbosity <silent|progress|breakdown|detail|debug>`"),
          "a non-numeric print_level lists the levels");
    // The command line and a JSON deck are madqc input as well.
    check(contains(read_error(world, dir, molecule_block, "scf", {"dft", "print_level=2"}), "`verbosity breakdown`"),
          "--dft=print_level=2 is retired");
    check(contains(read_error(world, dir,
                              R"({"response": {"print_level": 2}})"),
                   "`verbosity breakdown`"),
          "print_level in a JSON deck is retired");
}
void retired_key_cases(World& world, const fs::path& dir) {
    const std::vector<std::pair<std::string, std::vector<std::string>>> retired{
        {"dft", {"molecular_structure", "smear", "psp_calc", "pure_ae", "conv_only_dens"}},
        {"response", {"prefix", "fock_json_file", "archive", "nwchem", "nwchem_dir", "maxsub", "xc", "hfexalg",
                      "deriv", "dft_deriv", "localize", "engine", "step_restrict", "beta.shg", "beta.all_triplets",
                      "state_parallel", "state_parallel_groups", "state_parallel_min_states",
                      "state_parallel_property_group", "state_parallel_point_start_protocol",
                      "force_retry_removed_frequencies", "excited.owner_group"}}};
    for (const auto& [block, keys] : retired)
        for (const auto& key : keys)
            // The dft block is read by every workflow: retired in each of them.
            for (const auto* workflow : {"scf", "response", "nemo", "cis"}) {
                if (block == "response" && std::string(workflow) != "response") continue;
                const auto error = read_error(world, dir, cat({block, "\n  ", key, " 1\nend\n", molecule_block}), workflow);
                check(contains(error, cat({"`", key, "` has been retired"})),
                      cat({key, " in ", block, " (", workflow, ") is retired; got: ", error}));
            }
    // The plain response maxsub names both KAIN subspace keys.
    const auto maxsub = read_error(world, dir, cat({"response\n  maxsub 4\nend\n", molecule_block}), "response");
    check(contains(maxsub, "`freq.maxsub`") && contains(maxsub, "`excited.maxsub`"),
          cat({"maxsub names freq.maxsub and excited.maxsub; got: ", maxsub}));
    for (const auto* key : {"freq.maxsub", "excited.maxsub"}) {
        check(read_error(world, dir, cat({"response\n  ", key, " 3\nend\n", molecule_block}), "response").empty(),
              cat({key, " 3 reads"}));
        check(contains(read_error(world, dir, cat({"response\n  ", key, " 0\nend\n", molecule_block}), "response"),
                       "must be at least 1"),
              cat({key, " 0 is refused"}));
    }
}

/// Step 6.4: each response solver has its own iteration settings.
void solver_settings_cases(World& world, const fs::path& dir) {
    const auto response = [](const std::string& lines) { return cat({"response\n", lines, "end\n", molecule_block}); };
    // The shared keys are retired; the message names both replacements.
    for (const auto& [old_key, leaf] : std::vector<std::pair<std::string, std::string>>{
             {"maxiter", "maxiter"}, {"kain", "kain"}, {"kain.min_residual", "kain_start_residual"},
             {"maxrotn", "maxrotn"}}) {
        const auto error = read_error(world, dir, response(cat({"  ", old_key, " 1\n"})), "response");
        check(contains(error, cat({"`", old_key, "` has been retired"})) && contains(error, cat({"`freq.", leaf, "`"})) &&
                  contains(error, cat({"`excited.", leaf, "`"})),
              cat({"response ", old_key, " names freq.", leaf, " and excited.", leaf, "; got: ", error}));
    }
    // The new keys read, each into its own solver.
    {
        const auto pm = read_deck(world, dir,
                                  response("  freq.maxiter 7\n  excited.maxiter 9\n  freq.kain false\n"
                                           "  excited.maxrotn 0.3\n  freq.kain_start_residual 0.02\n"
                                           "  excited.kain_start_residual 0\n"),
                                  "response");
        const auto& rp = pm.get<ResponseParameters>();
        check(rp.solver_maxiter("freq") == 7 && rp.solver_maxiter("excited") == 9, "freq.maxiter and excited.maxiter read");
        check(!rp.solver_kain("freq") && rp.solver_kain("excited"), "freq.kain false leaves excited.kain on");
        check(rp.solver_maxrotn("excited") == 0.3 && rp.solver_maxrotn("freq") == 0.5,
              "excited.maxrotn leaves freq.maxrotn at 0.5");
        check(rp.solver_kain_start_residual("freq") == 0.02 && rp.solver_kain_start_residual("excited") == 0.0,
              "the two kain_start_residual values read separately");
    }
    // Defaults, and no copy of the dft maxiter.
    {
        const auto pm = read_deck(world, dir, cat({"dft\n  maxiter 40\nend\n", molecule_block}), "response");
        const auto& rp = pm.get<ResponseParameters>();
        check(rp.solver_maxiter("freq") == 25 && rp.solver_maxiter("excited") == 25,
              "the dft maxiter no longer reaches the response limits (both 25)");
        check(rp.solver_kain("freq") && rp.solver_kain("excited"), "KAIN is on by default for both");
        check(rp.solver_kain_start_residual("freq") == 0.1 && rp.solver_kain_start_residual("excited") == 0.1,
              "kain_start_residual defaults 0.1");
    }
    for (const auto* key : {"freq.maxiter", "excited.maxiter"})
        check(contains(read_error(world, dir, response(cat({"  ", key, " 0\n"})), "response"), "must be at least 1"),
              cat({key, " 0 is refused"}));
    for (const auto* key : {"freq.maxrotn", "excited.maxrotn", "freq.kain_start_residual", "excited.kain_start_residual"})
        check(contains(read_error(world, dir, response(cat({"  ", key, " -1\n"})), "response"), "invalid nonnegative"),
              cat({key, " -1 is refused"}));
    // The listing: KAIN shown on under its new names, the retired names hidden,
    // and the nine dft keys that are errors left out.
    const ResponseParameters rp;
    check(rp.visible_input("freq.kain") && rp.visible_input("excited.kain") && rp.get<bool>("freq.kain") &&
              rp.get<bool>("excited.kain"),
          "the listing shows freq.kain and excited.kain as true");
    for (const auto* key : {"kain", "kain.min_residual", "maxiter", "maxrotn"})
        check(!rp.visible_input(key), cat({"the listing leaves out response ", key}));
    for (const bool owner : {false, true}) {
        CalculationParameters cp;
        if (owner) cp.enable_scf_inputs();
        for (const auto* key : {"gopt", "gtol", "gtest", "gval", "gprec", "gmaxiter", "ginitial_hessian", "algopt",
                                "nv_factor"})
            check(!cp.visible_input(key), cat({"the dft listing leaves out ", key}));
        check(cp.visible_input("maxiter") && cp.visible_input("nv_extra"), "the dft listing keeps maxiter and nv_extra");
    }
}

/// Step 6.4: per-solver convergence overrides, and unwritten targets listed as "unset".
void convergence_override_cases(World& world, const fs::path& dir) {
    const auto response = [](const std::string& lines) { return cat({"response\n", lines, "end\n", molecule_block}); };
    {
        const auto pm = read_deck(world, dir,
                                  response("  convergence.bsh_residual 5e-4\n  excited.convergence.density_change 1e-4\n"
                                           "  freq.convergence.kinetic_change 1e-3\n  excited.convergence.energy_change 1e-5\n"),
                                  "response");
        const auto& rp = pm.get<ResponseParameters>();
        check(rp.is_user_defined("excited.convergence.density_change") &&
                  rp.get<double>("excited.convergence.density_change") == 1e-4 &&
                  rp.get<double>("freq.convergence.kinetic_change") == 1e-3,
              "per-solver overrides read");
    }
    const auto energy = read_error(world, dir, response("  freq.convergence.energy_change 1e-5\n"), "response");
    check(contains(energy, "cannot judge an energy change"), cat({"freq.convergence.energy_change is refused; got: ", energy}));
    for (const auto* key : {"freq.convergence.bsh_residual", "excited.convergence.floor_factor"})
        check(contains(read_error(world, dir, response(cat({"  ", key, " -1\n"})), "response"), "invalid nonnegative"),
              cat({key, " -1 is refused"}));
    // The listing: "unset" in the value column of every unwritten target.
    const auto row = [](const std::string& listing, const std::string& key) {
        const auto at = listing.find(" " + key + "  ");
        return at == std::string::npos ? std::string() : listing.substr(at, listing.find('\n', at) - at);
    };
    {
        const ResponseParameters rp;
        const auto listing = rp.print_to_string();
        for (const auto* key : {"convergence.bsh_residual", "convergence.energy_change", "convergence.kinetic_change",
                                "convergence.floor_factor", "freq.convergence.bsh_residual",
                                "excited.convergence.energy_change"})
            check(contains(row(listing, key), "unset"), cat({"response listing shows ", key, " unset; got: ", row(listing, key)}));
        check(row(listing, "freq.convergence.energy_change").empty(), "freq.convergence.energy_change is not listed");
        check(!contains(row(listing, "freq.maxiter"), "unset"), "other keys show their value");
    }
    {
        CalculationParameters cp;
        cp.enable_scf_inputs();
        auto listing = cp.print_to_string();
        check(contains(row(listing, "convergence.bsh_residual"), "unset") &&
                  !contains(row(listing, "convergence.bsh_residual"), "-1"),
              cat({"dft listing shows an unwritten target unset; got: ", row(listing, "convergence.bsh_residual")}));
        cp.set_user_defined_value("convergence.bsh_residual", 1e-5);
        listing = cp.print_to_string();
        check(!contains(row(listing, "convergence.bsh_residual"), "unset"), "a written target shows its value");
    }
}

/// Step 6.4 commit 3: small renames and retirements.
void renamed_key_cases(World& world, const fs::path& dir) {
    const auto response = [](const std::string& lines) { return cat({"response\n", lines, "end\n", molecule_block}); };
    for (const auto& [line, replacement] : std::vector<std::pair<std::string, std::string>>{
             {"excited.enable true", "`excited.num_states N`"},
             {"seed.freq_tol 0.01", "`dalton.freq_tol`"},
             {"seed.es_y zero", "`dalton.es_y`"},
             {"dalton.dir /tmp", "in the io block"},
             {"beta.or true", "not implemented"},
             {"hdf5 true", "HDF5 restart is not supported"}}) {
        const auto key = line.substr(0, line.find(' '));
        const auto error = read_error(world, dir, response(cat({"  ", line, "\n"})), "response");
        check(contains(error, cat({"`", key, "` has been retired"})) && contains(error, replacement),
              cat({"response ", key, " is retired naming ", replacement, "; got: ", error}));
    }
    {
        const auto pm = read_deck(world, dir, response("  dipole.directions z\n"), "response");
        const auto& rp = pm.get<ResponseParameters>();
        check(rp.excited_num_states() == 0 && !rp.excited_enable(), "no excited states unless excited.num_states > 0");
    }
    {
        const auto pm = read_deck(world, dir, response("  excited.num_states 2\n"), "response");
        check(pm.get<ResponseParameters>().excited_enable(), "excited.num_states 2 turns excited states on");
    }
    {
        const auto pm = read_deck(world, dir, response("  dalton.freq_tol 0.01\n  dalton.es_y dalton\n"), "response");
        const auto& rp = pm.get<ResponseParameters>();
        check(rp.seed_freq_tol() == 0.01 && rp.seed_es_y() == "dalton", "dalton.freq_tol and dalton.es_y read");
    }
    const ResponseParameters rp;
    for (const auto* key : {"excited.enable", "seed.freq_tol", "seed.es_y", "dalton.dir", "beta.or", "hdf5"})
        check(!rp.visible_input(key), cat({"the listing leaves out response ", key}));
    for (const auto* key : {"dalton.freq_tol", "dalton.es_y", "excited.num_states"})
        check(rp.visible_input(key), cat({"the listing shows ", key}));
}

/// Step 6.4 commit 4: one `properties` list; Raman coordinates as lists.
void properties_cases(World& world, const fs::path& dir) {
    const auto response = [](const std::string& lines) { return cat({"response\n", lines, "end\n", molecule_block}); };
    for (const auto& [line, replacement] : std::vector<std::pair<std::string, std::string>>{
             {"requested_properties [polarizability]", "now `properties`"},
             {"property true", "`properties [...]`"},
             {"dipole true", "`properties [polarizability]`"},
             {"quadratic true", "`properties [hyperpolarizability]`"},
             {"nuclear true", "`properties [nuclear_states]`"},
             {"raman.nuc_atom 0", "`raman.atoms [..]`"},
             {"raman.nuc_axis 2", "`raman.atoms [..]`"}}) {
        const auto key = line.substr(0, line.find(' '));
        const auto error = read_error(world, dir, response(cat({"  ", line, "\n"})), "response");
        check(contains(error, cat({"`", key, "` has been retired"})) && contains(error, replacement),
              cat({"response ", key, " is retired naming ", replacement, "; got: ", error}));
    }
    {
        const auto pm = read_deck(world, dir, response("  dipole.directions z\n"), "response");
        check(pm.get<ResponseParameters>().requested_properties().empty(), "properties defaults to []");
    }
    {
        const auto pm = read_deck(world, dir, response("  properties [polarizability, raman, nuclear_states]\n"), "response");
        const auto props = pm.get<ResponseParameters>().requested_properties();
        check(props == std::vector<std::string>{"polarizability", "raman", "nuclear_states"}, "properties reads its list");
    }
    const auto unknown = read_error(world, dir, response("  properties [polarisability]\n"), "response");
    check(contains(unknown, "unknown property `polarisability`"), cat({"an unknown property is refused at input; got: ", unknown}));
    const ResponseParameters rp;
    for (const auto* key : {"requested_properties", "property", "dipole", "quadratic", "nuclear", "raman.nuc_atom",
                            "raman.nuc_axis"})
        check(!rp.visible_input(key), cat({"the listing leaves out response ", key}));
    check(rp.visible_input("properties") && rp.visible_input("raman.atoms"), "the listing shows properties and raman.atoms");
}

void unknown_key_cases(World& world, const fs::path& dir) {
    // Every block: the error names the key and the block.
    for (const auto* block : {"dft", "response", "nemo", "oep", "cc2", "tdhf", "pcm", "optimization", "io"})
        for (const auto* workflow : {"scf", "response", "nemo"}) {
            const auto error = read_error(world, dir, std::string(block) + "\n  zzqx_unheard_of 1\nend\n" + molecule_block,
                                          workflow);
            check(contains(error, "unknown key `zzqx_unheard_of` in the `" + std::string(block) + "` block") &&
                      !contains(error, "did you mean"),
                  std::string("unknown key in ") + block + " (" + workflow + "); got: " + error);
        }
    // The closest key, when one is close.
    const std::vector<std::tuple<std::string, std::string, std::string>> typos{
        {"oep", "oep_maxiter", "maxiter"},   // the example deck's line
        {"dft", "maxiterr", "maxiter"},
        {"dft", "protocl", "protocol"},
        {"response", "dipole.frequency", "dipole.frequencies"},
        {"io", "verbose", "verbosity"},
        {"tdhf", "nexcitation", "nexcitations"}};
    for (const auto& [block, key, suggestion] : typos) {
        const auto error = read_error(world, dir, cat({block, "\n  ", key, " 1\nend\n", molecule_block}),
                                      block == "response" ? "response" : "scf");
        check(contains(error, cat({"unknown key `", key, "` in the `", block, "` block; did you mean `", suggestion, "`?"})),
              cat({key, " suggests ", suggestion, "; got: ", error}));
    }
    // A retired key is not unknown: it keeps its own message.
    check(contains(read_error(world, dir, std::string("dft\n  smear 0.1\nend\n") + molecule_block), "`smear` has been retired"),
          "a retired key keeps its message");
    // The geometry block's atom lines are not keys.
    check(read_error(world, dir, std::string("dft\n  xc hf\nend\nmolecule\n  units atomic\n  H 0 0 0.7\n  H 0 0 -0.7\nend\n")).empty(),
          "atom lines in the molecule block read");
    // The command line and a JSON deck.
    check(contains(read_error(world, dir, molecule_block, "scf", {"dft", "maxiterr=3"}), "did you mean `maxiter`?"),
          "--dft=maxiterr=3 is unknown");
    check(contains(read_error(world, dir, R"({"dft": {"maxiterr": 3}})"), "unknown key `maxiterr` in the `dft` block"),
          "an unknown key in a JSON deck");
}

/// The response block's own `protocol` list (step 6.3, check A1): unwritten it
/// is empty and the response climbs the dft list; written, it must be a subset
/// of the dft list, in order, ending at the same level.
void response_protocol_cases(World& world, const fs::path& dir) {
    const auto deck = [](const std::string& response) {
        return cat({"dft\n  protocol [1e-4, 1e-6]\nend\n", response.empty() ? "" : "response\n  " + response + "\nend\n",
                    molecule_block});
    };
    {
        const auto pm = read_deck(world, dir, deck(""), "response");
        check(!pm.get<ResponseParameters>().is_user_defined("protocol") && pm.get<ResponseParameters>().protocol().empty(),
              "unwritten response protocol is empty: the response climbs the dft list");
    }
    for (const auto* written : {"protocol [1e-6]", "protocol [1e-4, 1e-6]"}) {
        const auto error = read_error(world, dir, deck(written), "response");
        check(error.empty(), std::string("response ") + written + " reads: " + error);
    }
    check(read_deck(world, dir, deck("protocol [1e-6]"), "response").get<ResponseParameters>().protocol() ==
              std::vector<double>{1e-6},
          "response protocol [1e-6] is read as written");
    const std::vector<std::tuple<std::string, std::string, std::string>> refused{
        {"protocol [1e-5, 1e-6]", "level 1e-05 is not a level of the dft `protocol` [1e-04, 1e-06]", "not a subset"},
        {"protocol [1e-4]", "the response `protocol` ends at 1e-04 and the dft `protocol` at 1e-06", "a different final level"},
        {"protocol []", "the response `protocol` list is empty", "an empty list"},
        {"protocol [1e-6, 1e-4]", "in order, coarse to fine, without repeats", "the wrong order"},
        {"protocol [1e-6, 1e-6]", "in order, coarse to fine, without repeats", "a repeated level"},
    };
    for (const auto& [written, message, what] : refused) {
        const auto error = read_error(world, dir, deck(written), "response");
        check(contains(error, message), cat({"response ", written, " (", what, ") is refused: got `", error, "`"}));
    }
    // The rules are the same in a JSON deck.
    check(contains(read_error(world, dir,
                              R"({"dft": {"protocol": [1e-4, 1e-6]}, "response": {"protocol": [1e-4]}})",
                              "response", {"geometry", "he"}),
                   "both lists must end at the same level"),
          "a JSON deck's response protocol keeps the same rules");
    // The pure rule, as the input reader calls it.
    check(response_protocol_error({1e-4, 1e-6, 1e-8}, {1e-6, 1e-8}).empty(), "a final slice of the dft list is allowed");
    check(response_protocol_error({1e-4, 1e-6, 1e-8}, {1e-4, 1e-8}).empty(), "a level may be skipped in the middle");
}

/// Pseudopotentials through madqc (step 6.3b, check U1): the molecule's flags,
/// charges and electron count for `psp_calc true`, one `ps<symbol>` atom, and a
/// plain all-electron molecule; `psp_calc true` with `pure_ae true` is an input
/// error; a missing gth.xml is named with the place searched; every workflow but
/// the ground state is refused (check R1).
void pseudopotential_cases(World& world, const fs::path& dir) {
    // psp_calc true: every atom is a pseudo-atom with its valence charge (Ne: 8).
    {
        const auto pm = read_deck(world, dir, "dft\n  xc hf\nend\nmolecule\n  psp_calc true\n  units atomic\n  Ne 0 0 0\nend\n");
        const auto& molecule = pm.get<Molecule>();
        check(molecule.natom() == 1 && molecule.get_pseudo_atom(0), "psp_calc true: the atom is a pseudo-atom");
        check(molecule.get_atom_charge(0) == 8.0, "psp_calc true: Ne carries Zeff 8");
        check(!molecule.parameters.pure_ae() && !molecule.parameters.is_user_defined("pure_ae"),
              "psp_calc true: pure_ae is derived false");
        check(!pm.get<CalculationParameters>().get<bool>("pure_ae"), "psp_calc true: the dft block's pure_ae follows");
        check(pm.get<CalculationParameters>().nalpha() == 4 && pm.get<CalculationParameters>().nbeta() == 4,
              "psp_calc true: 8 valence electrons");
    }
    // One ps<symbol> atom among all-electron atoms: that atom only.
    const std::string mixed = "dft\n  xc hf\nend\nmolecule\n  units atomic\n  H 0 0 -2\n  psNe 0 0 0\n  H 0 0 2\nend\n";
    {
        const auto pm = read_deck(world, dir, mixed);
        const auto& molecule = pm.get<Molecule>();
        int pseudo = -1, count = 0;
        for (std::size_t i = 0; i < molecule.natom(); ++i)
            if (molecule.get_pseudo_atom(i)) { pseudo = int(i); ++count; }
        check(count == 1 && molecule.get_atomic_number(pseudo) == 10 && molecule.get_atom_charge(pseudo) == 8.0,
              "one psNe: that atom alone is a pseudo-atom, with Zeff 8");
        for (std::size_t i = 0; i < molecule.natom(); ++i)
            if (int(i) != pseudo)
                check(molecule.get_atomic_number(i) == 1 && molecule.get_atom_charge(i) == 1.0,
                      "one psNe: the hydrogens stay all-electron");
        check(!molecule.parameters.psp_calc() && !molecule.parameters.pure_ae(),
              "one psNe: psp_calc stays false, pure_ae is derived false");
        check(pm.get<CalculationParameters>().nalpha() == 5, "one psNe: 8 + 1 + 1 electrons");
        // The atom keeps its flag through the JSON form (to_json, from_json).
        const auto json = molecule.to_json();
        check(json.at("symbols").dump().find("psNe") != std::string::npos, "one psNe: to_json writes psNe");
        Molecule back;
        back.from_json(json);
        bool same = back.natom() == molecule.natom();
        for (std::size_t i = 0; same && i < back.natom(); ++i)
            same = back.get_pseudo_atom(i) == molecule.get_pseudo_atom(i) &&
                   back.get_atom_charge(i) == molecule.get_atom_charge(i);
        check(same && !back.parameters.pure_ae(), "one psNe: from_json reads the same flags and charges back");
        // ... and through the printed form: madqc writes the SCF input it hands
        // the engine with Molecule::print (Applications.hpp, moldft_lib). Without
        // the `ps` prefix there, the atom ran all-electron (step 6.5).
        std::ostringstream printed;
        molecule.print_defined_only(printed);
        check(printed.str().find("psNe") != std::string::npos, "one psNe: Molecule::print writes psNe");
        const auto reread = read_deck(world, dir, "dft\n  xc hf\nend\n" + printed.str());
        const auto& again = reread.get<Molecule>();
        same = again.natom() == molecule.natom();
        for (std::size_t i = 0; same && i < again.natom(); ++i)
            same = again.get_pseudo_atom(i) == molecule.get_pseudo_atom(i) &&
                   again.get_atom_charge(i) == molecule.get_atom_charge(i);
        check(same && !again.parameters.pure_ae() && reread.get<CalculationParameters>().nalpha() == 5,
              "one psNe: the printed molecule reads back with the same flags, charges and electrons");
    }
    // Plain all-electron: nothing is derived.
    {
        const auto pm = read_deck(world, dir, "dft\n  xc hf\nend\nmolecule\n  units atomic\n  Ne 0 0 0\nend\n");
        const auto& molecule = pm.get<Molecule>();
        check(!molecule.get_pseudo_atom(0) && molecule.get_atom_charge(0) == 10.0, "all-electron: Ne has charge 10");
        check(molecule.parameters.pure_ae() &&
                  !molecule.parameters.to_json_if_precedence("derived").contains("pure_ae") &&
                  !molecule.parameters.to_json_if_precedence("defined").contains("pure_ae"),
              "all-electron: pure_ae keeps its default");
        check(pm.get<CalculationParameters>().nalpha() == 5, "all-electron: 10 electrons");
    }
    // psp_calc true with pure_ae true: an input error.
    {
        const auto error = read_error(world, dir, "dft\n  xc hf\nend\nmolecule\n  psp_calc true\n  pure_ae true\n  units atomic\n  Ne 0 0 0\nend\n");
        check(contains(error, "`pure_ae true` contradicts the pseudopotentials"),
              "psp_calc true with pure_ae true is an input error: got `" + error + "`");
    }
    // A missing gth.xml is named, with the place searched.
    {
        const auto empty = dir / "no_chemdata";
        if (world.rank() == 0) fs::create_directories(empty);
        world.gop.fence();
        const char* previous = std::getenv("MRA_CHEMDATA_DIR");
        const std::optional<std::string> saved = previous ? std::optional<std::string>(previous) : std::nullopt;
        setenv("MRA_CHEMDATA_DIR", empty.c_str(), 1);
        const auto error = read_error(world, dir, "dft\n  xc hf\nend\nmolecule\n  psp_calc true\n  units atomic\n  Ne 0 0 0\nend\n");
        if (saved) setenv("MRA_CHEMDATA_DIR", saved->c_str(), 1); else unsetenv("MRA_CHEMDATA_DIR");
        check(contains(error, "gth.xml was not found") && contains(error, (empty / "gth.xml").string()) &&
                  contains(error, "MRA_CHEMDATA_DIR"),
              "a missing gth.xml is named with the place searched: got `" + error + "`");
    }
    // Every workflow but the ground state is refused on pseudopotentials (R1).
    {
        const std::string refused = "on a pseudopotential ground state has never been run and is not a supported feature";
        const auto response = read_error(world, dir, mixed, "response");
        check(contains(response, "`--wf=response` " + refused) && contains(response, "pseudo-atom(s) psNe"),
              "--wf=response on pseudopotentials is refused: got `" + response + "`");
        const std::string psp_deck = "dft\n  xc hf\nend\nmolecule\n  psp_calc true\n  units atomic\n  Ne 0 0 0\nend\n";
        for (const auto* workflow : {"response", "nemo", "cis", "cc2", "mp2", "oep"}) {
            const auto error = read_error(world, dir, psp_deck, workflow);
            check(contains(error, std::string("`--wf=") + workflow + "` " + refused) && contains(error, "`psp_calc true`"),
                  std::string("--wf=") + workflow + " on pseudopotentials is refused: got `" + error + "`");
        }
        const auto optimize = read_error(world, dir, psp_deck, "scf", {"optimize", "true"});
        check(contains(optimize, "`--optimize`") && contains(optimize, refused), "--optimize on pseudopotentials is refused");
        check(read_error(world, dir, psp_deck, "scf").empty(), "--wf=scf on pseudopotentials reads");
        check(read_error(world, dir, std::string("dft\n  xc hf\nend\n") + molecule_block, "response").empty(),
              "--wf=response without pseudopotentials reads");
    }
}

/// madqc --wf=<workflow> <deck>, parse only: the block structure and every
/// group, as madqc reads them before any work. Prints one line per deck.
int parse_decks(World& world, int argc, char** argv) {
    int bad = 0;
    for (int i = 2; i + 1 < argc; i += 2) {
        const fs::path deck = fs::absolute(argv[i + 1]);
        const std::string workflow = argv[i];
        std::string error;
        const auto here = fs::current_path();
        try {
            fs::current_path(deck.parent_path());
            commandlineparser parser;
            parser.set_keyval_keep_case("input", deck.string());
            parser.set_keyval("wf", workflow);
            madqc::validate_workflow_input(world, parser);
            Params pm(world, parser);
        } catch (const std::exception& e) {
            error = e.what();
        }
        fs::current_path(here);
        if (!error.empty()) ++bad;
        if (world.rank() == 0)
            std::cout << (error.empty() ? "PARSES  " : "ERROR   ") << workflow << "  " << deck.string()
                      << (error.empty() ? "" : "\n        " + error) << std::endl;
    }
    return bad == 0 ? 0 : 1;
}
} // namespace

int main(int argc, char** argv) {
    if (argc > 1 && std::string(argv[1]) == "--parse") {
        initialize(argc, argv);
        int rc = 0;
        {
            World world(SafeMPI::COMM_WORLD);
            startup(world, argc, argv, true);
            rc = parse_decks(world, argc, argv);
        }
        finalize();
        return rc;
    }
    initialize(argc, argv);
    {
        World world(SafeMPI::COMM_WORLD);
        startup(world, argc, argv, true);
        std::string path;
        if (world.rank() == 0) {
            char name[] = "/tmp/madqc-input-XXXXXX";
            if (const char* created = mkdtemp(name)) path = created;
        }
        world.gop.broadcast_serializable(path, 0);
        MADNESS_CHECK_THROW(!path.empty(), "test temporary directory creation failed");
        verbosity_cases(world, path);
        retired_print_level_cases(world, path);
        retired_key_cases(world, path);
        solver_settings_cases(world, path);
        convergence_override_cases(world, path);
        renamed_key_cases(world, path);
        properties_cases(world, path);
        unknown_key_cases(world, path);
        response_protocol_cases(world, path);
        pseudopotential_cases(world, path);
        world.gop.fence();
        if (world.rank() == 0) fs::remove_all(path);
        world.gop.sum(failures);
        if (world.rank() == 0) std::cout << (failures == 0 ? "test_madqc_input passed\n" : "test_madqc_input FAILED\n");
    }
    finalize();
    return failures == 0 ? 0 : 1;
}
