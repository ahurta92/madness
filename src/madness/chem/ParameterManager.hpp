#pragma once
#include <madness/chem/CCParameters.h>
#include <madness/chem/CalculationParameters.h>
#include <madness/chem/SCFInput.h>
#include <madness/chem/IterationOutput.h>
#include <algorithm>
#include <madness/chem/ResponseParameters.hpp>
#include <madness/chem/TDHF.h>
#include <madness/chem/oep.h>
#include <madness/chem/pcm.h>
#include <madness/mra/QCCalculationParametersBase.h>

#include <madness/chem/lowrankfunction.h>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <type_traits>

using namespace madness;
using path = std::filesystem::path;

struct OptimizationParameters : public QCCalculationParametersBase {
  static constexpr const char *tag = "optimization";
  OptimizationParameters(const OptimizationParameters &other) = default;

  OptimizationParameters(World &world, const commandlineparser &parser)
      : OptimizationParameters() {
    read_input_and_commandline_options(world, parser, tag);
  }
  OptimizationParameters() {
    // No `method` here: the reference method comes from --wf=<scf|nemo>, and
    // --optimize says to optimize its geometry. Naming it twice invites the two
    // to disagree.
    initialize<int>("maxiter", 20, "maximum number of geometry steps");
    initialize<bool>("initial_hessian", false,
                     "compute inital hessian for optimization");
    initialize<std::string>("algopt", "bfgs", "hessian update used by MolOpt",
                            {"bfgs", "sr1"});
    initialize<double>("maxstep", 0.1,
                       "maximum step in any cartesian coordinate (a.u.)");
    // Gradient tolerances are independent of electronic density convergence.
    // The driver derives the energy/step defaults from the protocol; explicit
    // input values always take precedence.
    initialize<double>("etol", 1.e-5, "convergence: energy change");
    initialize<double>("gtol", 1.e-4, "convergence: maximum gradient element");
    initialize<double>("xtol", 1.e-4, "convergence: maximum cartesian step");
    initialize<double>("value_precision", 1.e-5, "assumed precision of the energy");
    initialize<double>("gradient_precision", 1.e-5,
                       "assumed precision of the gradient");
  }

  void set_protocol_defaults(double threshold) {
    set_derived_value("etol", std::max(1.0e-6, 2.0 * threshold));
    set_derived_value("xtol", 1.0e-3);
    set_derived_value("value_precision", std::max(1.0e-6, threshold));
  }

  std::string get_tag() const override { return std::string(tag); }

  using QCCalculationParametersBase::read_input_and_commandline_options;
  using QCCalculationParametersBase::print;

  [[nodiscard]] int get_maxiter() const { return get<int>("maxiter"); }
  [[nodiscard]] bool get_initial_hessian() const {
    return get<bool>("initial_hessian");
  }
  [[nodiscard]] std::string get_algopt() const {
    return get<std::string>("algopt");
  }
  [[nodiscard]] double get_maxstep() const { return get<double>("maxstep"); }
  [[nodiscard]] double get_etol() const { return get<double>("etol"); }
  [[nodiscard]] double get_gtol() const { return get<double>("gtol"); }
  [[nodiscard]] double get_xtol() const { return get<double>("xtol"); }
  [[nodiscard]] double get_value_precision() const {
    return get<double>("value_precision");
  }
  [[nodiscard]] double get_gradient_precision() const {
    return get<double>("gradient_precision");
  }
};

/// Deck-level `io` block (roadmap change 5): run-wide I/O configuration.
/// `backend` selects the restart-archive family every task that persists
/// MRA state writes (today: response; moldft & friends as they adopt it) —
/// it generalizes the response-only `response.hdf5` knob, which is kept as
/// a working alias. Future parallel-HDF5 knobs (collective I/O, per-dataset
/// compression) belong in this block, not per-task.
struct IOParameters : public QCCalculationParametersBase {
  static constexpr const char *tag = "io";
  IOParameters(const IOParameters &other) = default;

  IOParameters(World &world, const commandlineparser &parser)
      : IOParameters() {
    read_input_and_commandline_options(world, parser, tag);
  }
  IOParameters() {
    initialize<std::string>(
        "backend", "native",
        "restart-archive backend for tasks that support it: native "
        "(MADNESS parallel archives) or hdf5 (single .h5 blobs; requires a "
        "-DMADNESS_ENABLE_HDF5=ON build)",
        {"native", "hdf5"});
    initialize<std::string>(
        "dalton.dir", "",
        "run-wide Dalton seed directory: a DALTON run (loose RSPVEC + molden.inp, or a "
        "unique *.tar.gz). Read only by the blocks that say `seed dalton`: the dft "
        "block (molden orbitals for the ground state) and the response block (the "
        "frequency-dependent legs from XDIPLEN/... records, the excited states from "
        "EXCITLAB records). Set without any `seed dalton` it is an input error. The "
        "response-block `dalton.dir` is kept as an alias; this one wins when both are set.");
    initialize<std::string>(
        "verbosity", "detail",
        "how much every application of the run prints: silent (warnings only; "
        "summary.txt is still written), progress (one table per update and the "
        "summary at the end of the log), breakdown (adds the energy breakdown), "
        "detail (adds timings and per-value lines), debug (adds the engines' "
        "debug output)",
        {"silent", "progress", "breakdown", "detail", "debug"});
  }

  std::string get_tag() const override { return std::string(tag); }
  // D-128: a directory is a path: its case is kept (the deck reader and the
  // stored text lowercase every other value).
  std::set<std::string> case_sensitive_keys() const override { return {"dalton.dir"}; }

  using QCCalculationParametersBase::read_input_and_commandline_options;

  void print() const {
    madness::print("------------IO Parameters---------------");
    madness::print("Backend: ", get<std::string>("backend"));
    madness::print("-------------------------------------------");
  }

  [[nodiscard]] std::string backend() const {
    return get<std::string>("backend");
  }
  [[nodiscard]] bool hdf5() const { return backend() == "hdf5"; }
  [[nodiscard]] std::string dalton_dir() const {
    return get<std::string>("dalton.dir");
  }
  [[nodiscard]] madness::iteration::Verbosity verbosity() const {
    return madness::iteration::verbosity_from_name(get<std::string>("verbosity"));
  }
};

/// madqc's own retired keys, in any block of a madqc input (standalone
/// programs keep them). Returns the message, or an empty string.
inline std::string madqc_retired_key(const std::string &block,
                                     const std::string &key,
                                     const std::string &value) {
  namespace it = madness::iteration;
  if (key == "print_level") {
    // Each block had its own number; the run now has one named level.
    std::string level = "<silent|progress|breakdown|detail|debug>";
    try {
      std::size_t used = 0;
      const int number = std::stoi(value, &used);
      if (value.find_first_not_of(" \t", used) == std::string::npos)
        level = it::name(it::verbosity(number));
    } catch (const std::exception &) {
    }
    return "`print_level` (in the " + block +
           " block) has been retired: a madqc run has one level for every "
           "application, `verbosity " +
           level + "` in the `io` block";
  }
  return {};
}

namespace protocol_rules {
/// "1e-04": a protocol level as the input rules print it.
inline std::string protocol_level_text(double level) {
  std::ostringstream text;
  text << std::scientific << std::setprecision(0) << level;
  return text.str();
}
inline std::string protocol_list_text(const std::vector<double> &levels) {
  std::string text = "[";
  for (std::size_t i = 0; i < levels.size(); ++i)
    text += (i ? ", " : "") + protocol_level_text(levels[i]);
  return text + "]";
}
inline bool same_protocol_level(double a, double b) {
  return std::abs(a - b) <= 1e-12 * std::max(std::abs(a), std::abs(b));
}
} // namespace protocol_rules

/// The rules for a response block's own `protocol` list, against the dft
/// block's list: nonempty, every level a level of the dft list, in its order
/// without repeats, and the same last level (one calculation has one final
/// accuracy). The message for the first rule broken; empty when it holds.
[[nodiscard]] inline std::string
response_protocol_error(const std::vector<double> &ground,
                        const std::vector<double> &response) {
  if (response.empty())
    return "the response `protocol` list is empty: omit the key to use the dft "
           "block's list, or write at least its last level";
  std::size_t previous = 0;
  for (std::size_t i = 0; i < response.size(); ++i) {
    const auto at = std::find_if(ground.begin(), ground.end(), [&](double level) {
      return protocol_rules::same_protocol_level(level, response[i]);
    });
    if (at == ground.end())
      return "response `protocol` level " +
             protocol_rules::protocol_level_text(response[i]) +
             " is not a level of the dft `protocol` " +
             protocol_rules::protocol_list_text(ground) +
             "; every response level must be a ground-state level";
    const auto position = static_cast<std::size_t>(at - ground.begin());
    if (i > 0 && position <= previous)
      return "the response `protocol` " + protocol_rules::protocol_list_text(response) +
             " must follow the dft `protocol` " +
             protocol_rules::protocol_list_text(ground) +
             " in order, coarse to fine, without repeats";
    previous = position;
  }
  if (ground.empty() || !protocol_rules::same_protocol_level(response.back(), ground.back()))
    return "the response `protocol` ends at " +
           protocol_rules::protocol_level_text(response.back()) +
           " and the dft `protocol` at " +
           (ground.empty() ? std::string("nothing")
                           : protocol_rules::protocol_level_text(ground.back())) +
           ": both lists must end at the same level (one calculation has one "
           "final accuracy)";
  return {};
}

/// How a molecule asks for pseudopotentials: `psp_calc true`, or the
/// pseudo-atoms it holds (written `ps<symbol>`); empty when it does not.
[[nodiscard]] inline std::string pseudopotentials_asked(const Molecule &molecule) {
  if (molecule.parameters.psp_calc())
    return "`psp_calc true`";
  std::string atoms;
  for (std::size_t i = 0; i < molecule.natom(); ++i)
    if (molecule.get_pseudo_atom(i))
      atoms += (atoms.empty() ? "" : ", ") + std::string("ps") +
               get_atomic_data(molecule.get_atomic_number(i)).symbol;
  return atoms.empty() ? std::string() : "pseudo-atom(s) " + atoms;
}

/// Why madqc refuses a run on a molecule with pseudopotentials, or empty.
///
/// The ground state alone (`--wf=scf`, no `--optimize`) is supported. Every other workflow, and a geometry
/// optimization, on a pseudopotential ground state has never been run and is
/// not a supported feature; madqc refuses it before any work.
[[nodiscard]] inline std::string pseudopotential_workflow_error(const Molecule &molecule,
                                                                const std::string &workflow,
                                                                bool optimize) {
  const auto asked = pseudopotentials_asked(molecule);
  if (asked.empty() || (workflow == "scf" && !optimize))
    return {};
  const std::string what = optimize ? "a geometry optimization (`--optimize`)"
                                    : "`--wf=" + workflow + "`";
  return what + " on a pseudopotential ground state has never been run and is not a supported "
         "feature of madqc in this version: the molecule block asks for pseudopotentials (" +
         asked + "). Only the ground state, `--wf=scf`, runs with pseudopotentials. See "
         "KNOWN_ISSUES.md beside the madqc README.";
}

/// The rules madqc adds to every block of its input.
inline ProgramInputRules madqc_input_rules() {
  ProgramInputRules rules;
  rules.retired = madqc_retired_key;
  rules.unknown_keys_are_errors = true;
  rules.pseudopotentials_ground_state_only = true;
  return rules;
}

template <typename... Groups> class ParameterManager {
  std::tuple<Groups...> groups_;
  commandlineparser parser_;
  nlohmann::json all_input_json_;

  World &world_;

  // helper to invoke each group’s JSON export:
  template <typename G> void addGroupJson() {
    const auto &g = std::get<G>(groups_);
    auto j = g.to_json_if_precedence("defined");
    // if (world_.rank() == 0) {
    //   madness::print("Group: ", G::tag, " JSON: ", j.dump(4));
    // }
    if (!j.is_null())
      all_input_json_[G::tag] = j;
  }

public:
  ParameterManager() : world_(World::get_default()) {}

  /// Empty independent groups, populated by a scoped input reader.
  explicit ParameterManager(World &world) : world_(world) {}

  /// "Master" ctor: takes any single intput file, JSON or plain-text
  // ParameterManager(World &w, const path &filename) : world_(w) {
  ParameterManager(World &w, const commandlineparser &parser)
      : parser_(parser), world_(w) {
    // parser_.set_keyval("input", filename);
    //
    const bool user_defined_prefix = parser_.key_exists("user_defined_prefix");
    std::string inputfile = parser.value("input");
    std::string prefix_from_input = commandlineparser::remove_extension(
        commandlineparser::base_name(inputfile));

    const path &filename = parser_.value("input");
    // madqc's own input rules hold while its blocks are read, and only then:
    // engines that read a block again later keep their standalone rules.
    const ScopedProgramInputRules rules(madqc_input_rules());

    std::string json_text;
    if (world_.rank() == 0) {
      std::ifstream input(filename);
      std::ostringstream contents; contents << input.rdbuf();
      if (json::accept(contents.str())) json_text = contents.str();
    }
    world_.gop.broadcast_serializable(json_text, 0);
    if (!json_text.empty()) {
      initFromJson(json::parse(json_text));
      // invoke each group’s JSON parser:
    } else {
      // plain-text file
      initFromText(filename);
    }

    // Prefix precedence, highest first: --prefix on the command line, then a
    // `prefix` in the deck's dft block, then the input file's base name, then
    // the "mad" default. This must be layered in AFTER the deck is parsed:
    // set_derived_value does not override an already-defined value, so a
    // deck-level prefix survives while the file-name fallback still applies
    // when the deck is silent. CalculationParameters::prefix() is the single
    // source of truth (see prefix() below) — computing it up front into a
    // separate member shadowed the deck value.
    auto &cparam = get<CalculationParameters>();
    if (user_defined_prefix) {
      cparam.set_user_defined_value("prefix", parser_.value_raw("prefix"));
    } else if (prefix_from_input != "input") {
      cparam.set_derived_value("prefix", prefix_from_input);
    }

    set_derived_values();
  }

  /// here comes some logic for the calculation, e.g. the number of electrons
  /// derived from the molecule
  void set_derived_values() {
    // A program that runs pseudopotentials for the ground state only (madqc)
    // refuses every other workflow on them before any work.
    if (const auto *rules = ScopedProgramInputRules::active();
        rules && rules->pseudopotentials_ground_state_only)
      if (const auto error = pseudopotential_workflow_error(
              this->get<Molecule>(), workflow_name(), parser_.key_exists("optimize"));
          !error.empty())
        throw std::invalid_argument(error);
    auto &cparam = this->get<CalculationParameters>();
    auto &mol = this->get<Molecule>();
    if (cparam.template get<bool>("psp_calc")) {
      mol.parameters.set_user_defined_value("psp_calc", true);
    }
    const std::string gth_file = CalculationParameters::select_gth_file(
        cparam.xc(), mol.parameters.psp_file());
    mol.update_pseudo_atom_charges(gth_file);
    if (!mol.parameters.pure_ae()) {
      mol.parameters.set_user_defined_value("psp_file", gth_file);
      if (!mol.parameters.no_orient()) mol.orient();
    }
    cparam.set_derived_values(mol);
    // Derived blocks inherit the numerical knobs of the dft block unless the
    // deck sets them in the derived block itself (set_derived_value never
    // overrides a user-defined value). The response climbs the dft block's
    // `protocol` list unless the response block writes its own, which must
    // keep to response_protocol_error's rules (checked here, before anything
    // runs); dconv used to be an independent default (1e-6) that silently
    // disagreed with the dft block. The response solvers' iteration limits are
    // their own (`freq.maxiter`, `excited.maxiter`, step 6.4): a ground-state
    // setting no longer changes them.
    // One level for the run: the io block's `verbosity`. The response reads it
    // directly (madqc_adapter.hpp); the ground state and cis read a number of
    // their own, so they get the matching print_level. Only a written verbosity
    // is passed down: unwritten, each block keeps its default (3, detail) and the
    // cc2 builder its own 2, which is what a default run printed before.
    if (const auto &io = this->get<IOParameters>(); io.is_user_defined("verbosity")) {
      const int number = madness::iteration::print_level(io.verbosity());
      cparam.set_user_defined_value("print_level", number);
      this->get<TDHFParameters>().set_user_defined_value("print_level", number);
    }
    auto &rp = this->get<ResponseParameters>();
    if (const auto error = rp.properties_error(); !error.empty())
        throw std::invalid_argument(error);
    if (rp.is_user_defined("protocol"))
      if (const auto error = response_protocol_error(cparam.protocol(), rp.protocol());
          !error.empty())
        throw std::invalid_argument(error);
    // Response dconv: when the deck does not set it, derive it from the finest
    // protocol threshold as 100 x thresh. The solvers gate at 5 x max(thresh,
    // dconv) (convergence_policy.hpp). The factor is empirical: the BSH
    // amplitude residual of a converged FD leg plateaus at ~2-6e-5 for
    // thresh 1e-6/k8 and at ~4-8e-6 for thresh 1e-8/k10 (closeout series,
    // 2026-09-11; the density residual keeps falling to ~1e-7), so dconv =
    // thresh (gate 5e-8) is unattainable and burned 60 iterations per leg,
    // while 100 x thresh gives the validated 1e-4 at 1e-6 and a gate of 5e-6
    // at 1e-8, just above the floor. A tighter series sets dconv explicitly.
    const auto proto = cparam.protocol();
    const double finest = proto.empty() ? 1.0e-6 : *std::min_element(proto.begin(), proto.end());
    rp.set_derived_value("dconv", 100.0 * finest);
  }

  /// dump out the merged JSON
  [[nodiscard]] const nlohmann::json &getAllInputJson() const {
    return all_input_json_;
  }

  /// access a particular group by type:
  template <typename G> const G &get() const { return std::get<G>(groups_); }
  template <typename G> G &get() { return std::get<G>(groups_); }
  template <typename G> void set(const G &g) { std::get<G>(groups_) = g; }
  /// The run-level output prefix. Delegates to CalculationParameters so a
  /// `prefix` set in the deck (or later via set_derived_value) is honored by
  /// everything that names files or directories from it.
  std::string prefix() const { return get<CalculationParameters>().prefix(); }

  /// pretty-print everything
  void print_all() const { (print_group_if_defined<Groups>(), ...); }

private:
  /// the workflow named on the command line (`--wf`), `scf` when none is
  [[nodiscard]] std::string workflow_name() const {
    return parser_.key_exists("workflow") ? parser_.value("workflow") :
        parser_.key_exists("wf") ? parser_.value("wf") :
        parser_.key_exists("w") ? parser_.value("w") : "scf";
  }
  [[nodiscard]] bool shared_scf_owner() const {
    const auto workflow = workflow_name();
    return workflow == "scf" || workflow == "response";
  }
  template <class G> G read_group() {
    if constexpr (std::is_same_v<G, CalculationParameters>) {
      if (shared_scf_owner()) return read_scf_parameters(world_, parser_);
    }
    return G(world_, parser_);
  }
  void initFromJson(const nlohmann::json &j) {
    (
        [&] {
          std::string input_error;
          try {
          if constexpr (std::is_base_of_v<QCCalculationParametersBase, Groups>) {
            if (j.contains(Groups::tag))
              for (const auto &[key, value] : j.at(Groups::tag).items())
                if (auto message = madqc_retired_key(
                        Groups::tag, key,
                        value.is_string() ? value.template get<std::string>() : value.dump());
                    !message.empty())
                  throw std::invalid_argument(message);
                else if (!std::get<Groups>(groups_).parameter_exists(key))
                  throw std::invalid_argument(
                      std::get<Groups>(groups_).unknown_key_message(key, Groups::tag));
          }
          if constexpr (std::is_same_v<Groups, CalculationParameters> ||
                        std::is_same_v<Groups, ResponseParameters>) {
            auto &group = std::get<Groups>(groups_);
            if constexpr (std::is_same_v<Groups, CalculationParameters>)
              if (shared_scf_owner()) group.enable_scf_inputs();
            if (j.contains(Groups::tag))
              for (const auto &[key, value] : j.at(Groups::tag).items())
                group.validate_input_value(key, value.is_string() ? value.template get<std::string>() : value.dump());
          }
          if (j.contains(Groups::tag)) {
            std::get<Groups>(groups_).from_json(j.at(Groups::tag));
          }
          } catch (const std::exception& error) { input_error = error.what(); }
          int failing_rank = input_error.empty() ? world_.size() : world_.rank();
          world_.gop.min(failing_rank);
          if (failing_rank != world_.size()) {
            world_.gop.broadcast_serializable(input_error, failing_rank);
            throw std::runtime_error(input_error);
          }
          // Layer command-line overrides (--group=key=val) ON TOP of the JSON,
          // exactly as initFromText gets them through the file+CLI parser.
          // Without this, JSON-format decks silently ignored CLI overrides
          // (review MED). Applies to defaults too when the tag is absent.
          // Only the QCCalculationParametersBase-derived groups have the
          // override machinery — Molecule (also in the tuple) does not, so
          // guard with if constexpr.
          if constexpr (std::is_base_of_v<QCCalculationParametersBase, Groups>) {
            std::get<Groups>(groups_).read_commandline_options(world_, parser_,
                                                               Groups::tag);
          } else if constexpr (std::is_same_v<Groups, Molecule>) {
            // Geometry convenience options override JSON just as they override
            // text decks. Molecule is not a parameter group, so it needs its
            // own collective reader rather than read_commandline_options.
            if (parser_.key_exists("geometry") || parser_.key_exists("molecule"))
              std::get<Groups>(groups_) = Molecule(world_, parser_);
            else if (!j.contains(Groups::tag))
              throw std::runtime_error("missing molecular geometry in JSON input");
          }
        }(),
        ...);

    all_input_json_ = j;
  }
  // 1) read from a plain-text “.inp” file
  void initFromText(const path &filename) {
    // parser_.set_keyval("input", filename);
    // invoke each group’s file+CLI parser:
    ((void)(std::get<Groups>(groups_) = read_group<Groups>()), ...);

    // collect JSON for any defined keys:
    ((void)addGroupJson<Groups>(), ...);
  }

  template <typename G> void print_group_if_defined() const {
    const auto &g = std::get<G>(groups_);
    // grab only the user-defined values:
    auto j = g.to_json_if_precedence("defined");
    // json.empty() is true if no user-defined values
    if (!j.empty()) {
      g.print();
    }
  }
  static bool is_json_file(const path &f) {
    std::ifstream input_file_stream(f);
    bool is_json = json::accept(input_file_stream);
    input_file_stream.close();
    return is_json;
  }
  static json read_json_file(const path &input_file) {
    std::ifstream input_file_stream(input_file);
    auto j = json::parse(input_file_stream);
    input_file_stream.close();
    return j;
  }
};

// Define a concrete aliased ParameterManager type
using Params = ParameterManager<CalculationParameters,
                                ResponseParameters,
                                Nemo::NemoCalculationParameters,
                                OptimizationParameters,
                                OEP_Parameters,
                                TDHFParameters,
                                CCParameters,
                                PCMParameters,
                                LowRankFunctionParameters,
                                Molecule,
                                IOParameters>;
