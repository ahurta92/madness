// madqc input rules: the run-wide `verbosity` key and the keys madqc retires
// in every block. Parse only; nothing is computed.
#include <madness/chem/ParameterManager.hpp>
#include <madness/chem/IterationOutput.h>

#include <filesystem>
#include <fstream>
#include <functional>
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
} // namespace

int main(int argc, char** argv) {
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
        world.gop.fence();
        if (world.rank() == 0) fs::remove_all(path);
        world.gop.sum(failures);
        if (world.rank() == 0) std::cout << (failures == 0 ? "test_madqc_input passed\n" : "test_madqc_input FAILED\n");
    }
    finalize();
    return failures == 0 ? 0 : 1;
}
