#pragma once

#include <madness/chem/CalculationOutcome.h>
#include <madness/chem/IterationOutput.h>
#include <madness/chem/MetricRecords.h>
#include <madness/chem/RunFiles.h>
#include <madness/chem/InputWriter.hpp>
#include <madness/chem/ParameterManager.hpp>
#include <madness/chem/PathManager.hpp>
#include <madness/chem/Results.h>
#include <madness/chem/SCFRun.h>
#include <madness/chem/SCFTargetAdapter.hpp>
#include <madness/chem/molopt.h>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iterator>
#include <map>
#include <memory>
#include <optional>
#include <sstream>
#include <string>
#include <system_error>
#include <type_traits>
#include <utility>

namespace madness {
enum class NextAction { Ok, ReloadOnly, Restart, Redo };

class SCF; // forward decl for StepContext::reference

/// Typed artifacts handed from one workflow step to the next, threaded through
/// Workflow::run and Driver::execute (madqc ARCHITECTURE_ROADMAP change 1).
///
/// This replaces the cwd/mad.in side channels for downstream geometry + archive
/// discovery. The build-time shared_ptr capture of the ground-state reference
/// remains a supported compatibility path — a producer that can expose a live
/// SCF publishes it here (`reference`), and a consumer prefers it when present.
///
/// Producers set fields in publish_to_context(); consumers read them in
/// consume_context(). Everything is optional: an unset field means "no upstream
/// value — fall back to the build-time / input value".
struct StepContext {
  /// Absolute shared store root for adopted single-point workflows.
  std::filesystem::path shared_run_root;
  /// The molecule the next step should use (possibly optimized/displaced).
  std::optional<Molecule> molecule;
  /// Live ground-state reference engine, if an upstream SCF step exposed one.
  std::shared_ptr<SCF> reference;
  /// Live Nemo-based ground-state reference, if an upstream nemo step exposed
  /// one. Deliberately a SECOND field rather than a widening of `reference`:
  /// SCF (SCF.h) and Nemo (via NemoBase) share no base class, and aliasing a
  /// Nemo's inner SCF into `reference` would silently re-point consumers that
  /// expect a standalone SCF engine (ResponseApplication).
  std::shared_ptr<Nemo> nemo_reference;
  /// Named archive/output paths (absolute), e.g. "restartdata" -> path.
  std::map<std::string, std::filesystem::path> archives;
  /// Free-form JSON for artifacts not yet first-class.
  nlohmann::json blob = nlohmann::json::object();
};

/// True iff `a` and `b` describe the same nuclear framework: equal atom count
/// and, per atom, equal element/charge/mass and a displacement below the 1e-10
/// threshold Atom::operator== already applies.
///
/// Deliberately ignores derived state (rcut, pointgroup, field, molecular
/// parameters). Those differ across a JSON round trip -- from_json re-orients
/// the molecule -- which is why Molecule::operator== is not usable as a geometry
/// guard. Lives here rather than in molecule.h only to avoid making every
/// translation unit in the tree rebuild for it; molecule.h is its natural home
/// once something outside this header needs it.
inline bool same_nuclear_framework(const Molecule &a, const Molecule &b) {
  if (a.natom() != b.natom())
    return false;
  for (unsigned int i = 0; i < a.natom(); ++i)
    if (!(a.get_atom(i) == b.get_atom(i)))
      return false;
  return true;
}

/// Consumer-side precondition for the steps that cannot adopt an upstream
/// reference (madqc ARCHITECTURE_ROADMAP change 1).
///
/// CC2, TDHF and OEP build their engine from a reference captured when the
/// workflow is ASSEMBLED, not when it runs: CC2's ctor calls set_protocol on it
/// and builds its own TDHF + CCPotentials from it, TDHF freezes its derived
/// parameters off it, and OEP's own Nemo base is constructed FROM it. So a
/// reference or geometry published later cannot be adopted, and the partial
/// hooks that look like they would do it (TDHF::set_reference,
/// OEP::set_reference, CCPotentials::reset_nemo) each swap only part of the
/// state and would leave a silently inconsistent object. Until engine
/// construction moves into run(), the honest thing a consumer can do is verify
/// that the threaded context agrees with what it was built on -- so a
/// mis-chained workflow fails loudly instead of writing out a correlation
/// energy computed at the wrong geometry.
///
/// @param[in] ctx         the context Workflow::run threads task-to-task
/// @param[in] reference    the build-time reference this step's engine uses
/// @param[in] step_label  "cc2" / "cis" / "oep", for diagnostics only
/// @param[in] world       for rank-0 printing
inline void check_context_matches_reference(const StepContext &ctx,
                                            const Nemo &reference,
                                            const char *step_label,
                                            World &world) {
  // Messages passed to MADNESS_CHECK_THROW must be string literals:
  // MadnessException stores a bare const char* and does not copy it, so a
  // temporary std::string's c_str() would dangle by the time what() is called.
  // Runtime detail goes into the rank-0 print next to each check instead.
  if (ctx.nemo_reference && ctx.nemo_reference.get() != &reference) {
    if (world.rank() == 0)
      print("StepContext reference mismatch in step", step_label);
    MADNESS_CHECK_THROW(
        false,
        "StepContext carries a different ground-state reference than this step "
        "was constructed with; cc2/cis/oep build their engine when the workflow "
        "is assembled and cannot adopt a reference published later. See "
        "src/apps/madqc/STEP_CONTEXT.md");
  }

  // Only meaningful when the published molecule came from some producer other
  // than our own reference. When the upstream reference IS our engine,
  // ctx.molecule is by construction the geometry it ran at, and any difference
  // is JSON-round-trip / re-orientation noise against a 1e-10 threshold.
  if (!ctx.nemo_reference && ctx.molecule && ctx.molecule->natom() > 0) {
    if (!same_nuclear_framework(*ctx.molecule, reference.molecule())) {
      if (world.rank() == 0) {
        print("geometry published by an upstream step, in step", step_label);
        ctx.molecule->print();
        print("geometry this step's engine was constructed with:");
        reference.molecule().print();
      }
      MADNESS_CHECK_THROW(
          false,
          "An upstream step published a geometry that differs from the one this "
          "step's engine was constructed with; cc2/cis/oep freeze the nuclear "
          "framework at workflow-assembly time and cannot run at an upstream "
          "optimized or displaced geometry. Run the method as its own workflow "
          "at that geometry; see src/apps/madqc/STEP_CONTEXT.md");
    }
  }

  // A reference engine that was constructed but never solved or reloaded has no
  // orbitals: CC2 would call compute_fock_matrix on an empty amo, TDHF and OEP
  // would fail their own check_converged gate much deeper in. Reachable when the
  // upstream SCF results were reused (NextAction::ReloadOnly) and no restartdata
  // archive existed to reload the MOs from -- i.e. the deck set `save false`.
  if (reference.get_calc()->get_amo().empty()) {
    if (world.rank() == 0)
      print("empty reference orbitals in step", step_label);
    MADNESS_CHECK_THROW(
        false,
        "The upstream ground state has no orbitals: its results were reused from "
        "a checkpoint, but no restartdata archive was available to reload the "
        "MOs from, so the reference engine was only constructed. cc2/cis/oep "
        "need a live converged reference. Set `save 1` in the dft group, or "
        "delete the reference step's calc_info.json to recompute");
  }

  if (world.rank() == 0) {
    print("step", step_label,
          ": ground-state reference confirmed via StepContext");
    const auto it = ctx.archives.find("restartdata");
    if (it != ctx.archives.end())
      print("  upstream restartdata archive:", it->second.string());
  }
}

// Scoped CWD: changes the current directory to the given one, and restores when
// the object goes out of scope
struct ScopedCWD {
  std::filesystem::path old_cwd;

  explicit ScopedCWD(const std::filesystem::path &new_dir) {
    old_cwd = std::filesystem::current_path();
    std::filesystem::current_path(new_dir);
  }

  ~ScopedCWD() { std::filesystem::current_path(old_cwd); }
};

/// The applications that write an entry in a shared run's results.json: each
/// application's name (Application::application_name) and the calculation_id
/// of its entry. A workflow made only of these applications writes no
/// <prefix>.calc_info.json (qcapp::Workflow::run); a workflow that includes any
/// other application writes it in full, for that application's checks. Giving
/// another application a results.json entry adds its line here.
inline const std::map<std::string, std::string, std::less<>> &results_json_applications() {
  static const std::map<std::string, std::string, std::less<>> entries{
      {"moldft", "ground_state"},
      {"molresponse", "response"},
  };
  return entries;
}

class Application {
public:
  explicit Application(const Params &p) : params_(p) {}

  virtual ~Application() = default;

  void set_shared_run_root(const std::filesystem::path& root) { shared_run_root_ = root; }

  // run: write all outputs under the given directory
  virtual void run(const std::filesystem::path &workdir) = 0;

  /// Consume artifacts published by an upstream step. Called BEFORE run().
  /// Default no-op; override to read the shared StepContext (e.g. a response
  /// step preferring the upstream ground-state reference / geometry).
  virtual void consume_context(const StepContext & /*ctx*/) {}

  /// Publish this step's typed outputs into the shared StepContext for
  /// downstream steps. Called AFTER run(). Default no-op.
  virtual void publish_to_context(StepContext & /*ctx*/) {}

  // optional hook to return a JSON fragment of this app's main results
  [[nodiscard]] virtual nlohmann::json results() const = 0;

  /// Engines adopt this handoff alongside their convergence layer. Absence
  /// retains an unadopted engine's existing path; it is not a convergence claim.
  [[nodiscard]] virtual std::optional<CalculationOutcome> outcome() const {
    return std::nullopt;
  }

  /// The application's name, as results_json_applications() lists it; empty
  /// for an application that does not name itself.
  [[nodiscard]] virtual std::string application_name() const { return {}; }

  /// The entry this application writes in a shared run's results.json, as
  /// {calculation_id, application}, from results_json_applications(); none for
  /// an application that writes none. A run that fails in it records the
  /// failure under that entry.
  [[nodiscard]] virtual std::optional<std::pair<std::string, std::string>> results_entry() const {
    const auto &entries = results_json_applications();
    const auto entry = entries.find(application_name());
    if (entry == entries.end()) return std::nullopt;
    return std::pair<std::string, std::string>{entry->second, entry->first};
  }

  virtual void print_parameters(World &world) const = 0;

  /// check if this calculation has a json with results
  [[nodiscard]] virtual bool has_results(const std::string &filename) const {
    // check if the results file exists
    // return std::filesystem::exists(workdir_ / filename);
    return std::filesystem::exists(filename);
  }

  [[nodiscard]] virtual bool verify_molecule(const nlohmann::json &j) const {
    // check if some key parameters of the calculation match:
    // molecule, box size, nmo_alpha, nmo_beta
    Molecule mol1 = params_.get<Molecule>();
    Molecule mol2;
    mol2.from_json(j["molecule"]);
    if (not(mol1 == mol2)) {
      print("molecule mismatch");
      mol1.print();
      mol2.print();
      return false;
    }
    return true;
  }

  /// read the results from a json file
  [[nodiscard]] virtual nlohmann::json
  read_results(const std::string &filename) const {
    if (has_results(filename)) {
      std::ifstream ifs(filename);
      nlohmann::json j;
      ifs >> j;
      ifs.close();
      // if (not verify_molecule(j))
      // {
      //   std::string msg =
      //       "Results file " + filename + " does not match the parameters of
      //       the calculation";
      //   print(msg);
      //   return nlohmann::json(); // return empty json
      // }
      return j;
    } else {
      std::string msg = "Results file " + filename + " does not exist in " +
                        std::filesystem::current_path().string();
      MADNESS_EXCEPTION(msg.c_str(), 1);
    }
    return nlohmann::json();
  }

protected:
  std::filesystem::path shared_run_root_;
  Params params_;
  nlohmann::json results_;
};

template <typename Library> class SCFApplication : public Application {
private:
public:
  using Calc = typename Library::Calc;

  [[nodiscard]] std::string application_name() const override { return Library::label(); }

  explicit SCFApplication(World &w, const Params &p)
      : Application(p), world_(w) {}

  // Give downstream steps the live calc
  std::shared_ptr<Calc> calc() { return lib_.calc(world_, params_); }
  void set_calc_workdir(const std::filesystem::path &workdir) {
    calc()->work_dir = workdir;
  }

  /// Optional pre-run hook, invoked collectively INSIDE the SCF work directory
  /// (cwd = the task dir, before the engine decides where to start), only when
  /// the engine is about to run (Restart/Redo) and the ground state will start
  /// from its seed (decide_ground_start). The app layer uses it to convert a
  /// seed into <run>/seeds/ground_state/ (madqc: `seed dalton` -> the molden
  /// orbitals of `dalton.dir`), which the engine then reads. chem/ stays
  /// ignorant of where the seed comes from. Arguments: the work directory and
  /// the run folder.
  using PreRunHook = std::function<void(World &, const Params &,
                                        const std::filesystem::path &,
                                        const std::filesystem::path &)>;
  void set_pre_run_hook(PreRunHook h) { pre_run_hook_ = std::move(h); }

  /// `--optimize`: optimize the geometry on the ground state instead of
  /// computing it at the input geometry (moldft only).
  void set_geometry_optimization(bool on) {
    if constexpr (requires { lib_.optimize_geometry; }) lib_.optimize_geometry = on;
    else MADNESS_CHECK_THROW(!on, "this engine does not optimize geometries in a shared run folder");
  }

  // print parameters
  /// Print the *effective* parameters of this step (user-defined, derived and
  /// default values, as annotated by QCCalculationParametersBase::print), not
  /// the static template of available keys — Library::print_parameters() is the
  /// latter and is what `--print_parameters=<group>` is for.
  void print_parameters(World &world) const override {
    if (world.rank() != 0)
      return;
    if constexpr (std::is_same_v<Calc, SCF>) {
      if constexpr (requires { lib_.optimize_geometry; })
        if (lib_.optimize_geometry)
          params_.get<OptimizationParameters>().print(OptimizationParameters::tag, "end");
      params_.get<CalculationParameters>().print(
          CalculationParameters::tag, "end");
    } else {
      // Nemo-based engines carry an additional nemo block inside dft
      params_.get<CalculationParameters>().print(CalculationParameters::tag);
      params_.get<Nemo::NemoCalculationParameters>().print();
      print("end");
    }
  }

  // sets the calc working directory and runs the calculation
  void run(const std::filesystem::path &workdir) override {
    outcome_ = {};
    iteration::ElapsedTimer<> run_timer;
    // 1) set up a namedspaced directory for this run
    std::string label = Library::label();
    PathManager pm(workdir, shared_run_root_.empty() ? label : "ground_state");
    pm.create();
    {
      world_.gop.fence();
      ScopedCWD scwd(pm.dir());
      if (world_.rank() == 0) {
        std::cout << "Running SCF in " << pm.dir() << std::endl;
      }
      // 2) define the "checkpoint" file
      auto ckpt = label + ".calc_info.json";
      SCFResultsTuple empty_results;
      nlohmann::json j;
      NextAction action = madness::NextAction::Redo;
      if constexpr (!std::is_same_v<Calc, SCF>) {
      if (has_results(ckpt)) {
        try {
          // Parse INSIDE the try: a truncated/corrupt checkpoint (e.g. a
          // process killed mid-write) makes read_results throw, and that
          // throw must degrade to Redo rather than escaping past this catch
          // and bricking the restart.
          j = read_results(ckpt); // which results are we reading
          auto &[scf_r, properties, convergence, optr] = scf_results;
          scf_r.from_json(j["scf"]);
          properties.from_json(j["properties"]);
          convergence.from_json(j["convergence"]);
          action = lib_.valid(world_, scf_results, params_);

        } catch (...) {
          print("Failed to parse checkpoint file: ", ckpt);
          j = nlohmann::json(); // drop any partially-parsed data
          scf_results = empty_results;
          action = madness::NextAction::Redo;
        }
      } else {
        scf_results = empty_results;
        action = madness::NextAction::Redo;
      }

      // Guard against reusing a checkpoint computed for a DIFFERENT molecule.
      if (action != madness::NextAction::Redo &&
          !checkpoint_geometry_matches(j)) {
        if (world_.rank() == 0)
          print("WARNING: checkpoint geometry does not match the requested "
                "molecule; ignoring checkpoint and recomputing.");
        scf_results = empty_results;
        action = madness::NextAction::Redo;
      }
      // ... and against reusing one computed for a DIFFERENT Hamiltonian. The
      // engine makes this call for itself once it is built (plan_restart), but
      // nothing here builds it: valid() looks only at thresholds, properties and
      // the archive, all of which a changed `xc` leaves intact. So `madqc
      // --dft="xc=lda"` in a directory holding an `xc=hf` checkpoint returned the
      // HF energy as the LDA answer without ever constructing an SCF.
      if (action != madness::NextAction::Redo &&
          !checkpoint_hamiltonian_matches(j)) {
        if (world_.rank() == 0)
          print("WARNING: checkpoint was computed for a different Hamiltonian "
                "(or does not record which); ignoring checkpoint and recomputing.");
        scf_results = empty_results;
        action = madness::NextAction::Redo;
      }
      } // SCF uses shared native evidence, never an analysis report.
      // NB: nothing needs to be pushed into params_ for a restart. The engine
      // decides for itself where its orbitals come from (plan_restart, called
      // from MolecularEnergy::value and Nemo::value), reading the archive's
      // header rather than a flag set from out here. What used to live at this
      // point -- set_user_defined_value("restart", true) before the engine was
      // constructed, because a flag set afterwards never reached the ctor -- is
      // therefore gone along with the boolean it set.
      world_.gop.fence();
      // The engine is built from a regenerated input (mad.in) and echoes its
      // parameters (<prefix>.parameters.txt) in this folder before its saved
      // state can be judged. A refused launch writes nothing into the run
      // folder, so their earlier contents and time stamps are kept and put
      // back on a refusal.
      const auto kept = [&] {
        std::vector<KeptFile> files;
        if constexpr (std::is_same_v<Calc, SCF>) {
          if (world_.rank() == 0 && !shared_run_root_.empty())
            for (const auto &name : {std::string("mad.in"),
                                     params_.get<CalculationParameters>().prefix() + ".parameters.txt"}) {
              const auto path = std::filesystem::absolute(name);
              KeptFile file{path, std::nullopt, {}};
              if (std::filesystem::is_regular_file(path)) {
                std::ifstream in(path, std::ios::binary);
                file.text = std::string(std::istreambuf_iterator<char>(in), {});
                file.time = std::filesystem::last_write_time(path);
              }
              files.push_back(std::move(file));
            }
        }
        return files;
      }();
      set_calc_workdir(pm.dir());
      const auto reference = [this]() {
        if constexpr (std::is_same_v<Calc, SCF>) return calc();
        else return calc()->get_calc();
      }();
      if constexpr (std::is_same_v<Calc, SCF>)
        reference->checkpoint_root = shared_run_root_;
      reference->last_calculation_outcome.reset();
      const auto &requested = params_.get<CalculationParameters>();
      const double threshold = requested.protocol().back();
      const double density_limit = std::max(threshold, requested.dconv());
      auto params_copy = params_;

      // if okay and optimize we have to set Molecule to new geometry
      //
      if (world_.rank() == 0) {
        print("Molecule from params:");
        params_.get<Molecule>().print();
      }
      if (action == madness::NextAction::Ok ||
          action == madness::NextAction::ReloadOnly ||
          action == madness::NextAction::Restart) {
        if (world_.rank() == 0) {
          print("Saved SCF results found; the engine validates native state before reuse");
          print("Ensure we are running on the correct molecule geometry");
        }

        auto &mol = params_.get<Molecule>();
        mol.from_json(j["scf"]["molecule"]);
      }
      if (world_.rank() == 0) {
        print("Molecule from scf results :");
        params_.get<Molecule>().print();
      }

      world_.gop.fence();

      if (world_.rank() == 0)
        print("Next action is ", static_cast<int>(action),
              " (0=Ok,1=ReloadOnly,2=Restart,3=Redo)");

      if constexpr (std::is_same_v<Calc, SCF>) {
        if (pre_run_hook_ && (action == madness::NextAction::Restart ||
                              action == madness::NextAction::Redo)) {
          const auto root = scf_checkpoint_directory(*reference);
          const auto start = decide_ground_start(
              saved_state_use_from_string(reference->param.restart()),
              seed_kind_from_string(reference->param.seed()),
              has_saved_ground_state(world_, root));
          if (start.source == GroundStartSource::seed) {
            pre_run_hook_(world_, params_, pm.dir(), root);
            world_.gop.fence();
          }
        }
      }
      if (action == madness::NextAction::Restart ||
          action == madness::NextAction::Redo || action == madness::NextAction::Ok) {
        // Native-state actions run the engine. Restart vs Redo used to select
        // where the orbitals came from; that is now the
        // engine's own decision (plan_restart, from the archive header), so the
        // distinction survives only as a diagnostic. The action is still passed
        // through for the log rather than hardcoding one.
        try {
          scf_results = lib_.run(world_, params_, action);
        } catch (const madness::saved_state::records::Refused &) {
          for (const auto &file : kept) put_back(file);
          throw;
        }
        // A reused ground state holds its records until the launch is
        // accepted (iteration::launch_write); should a later step refuse the
        // launch, these files go back as they were too.
        for (const auto &file : kept)
          iteration::on_launch_refused([file] { put_back(file); });
        // Ok also goes through the native restart planner. A saved JSON report
        // cannot qualify reprojected/padded functions or a different operator.
        // The engine reuses a qualified archive without solving; otherwise it
        // resumes under its existing restart rules.
      } else {
        // ReloadOnly: results stand, and there is no archive to reload from, so
        // the engine has no orbitals. Harmless for a standalone scf/nemo run;
        // check_context_matches_reference reports it if a chained step then
        // needs a live reference.
        lib_.calc(world_, params_); // just set up the calc without running
      }

      // // Need work (Restart or Redo) — both call run()
      // scf_results = lib_.run(world_, params_);

      results_["scf"] = std::get<0>(scf_results).to_json();
      results_["properties"] = std::get<1>(scf_results).to_json();
      results_["convergence"] = std::get<2>(scf_results).to_json();
      results_["molecule"] = std::get<0>(scf_results).scf_molecule.to_json();
      results_["optimization_results"] = std::get<3>(scf_results).to_json();
      // what these numbers are a solution of, so the next invocation can tell
      // whether they answer its question -- see checkpoint_hamiltonian_matches
      results_["hamiltonian"] = checkpoint_hamiltonian();
      // Backward-compatible top-level fields expected by existing scripted tests.
      // Keep these in sync with the nested "scf/properties/convergence" schema.
      results_["model"] = "scf";
      results_["scf_total_energy"] = results_["scf"]["scf_total_energy"];
      results_["scf_eigenvalues_a"] = results_["scf"]["scf_eigenvalues_a"];
      results_["scf_fock_a"] = results_["scf"]["scf_fock_a"];
      // Open-shell: mirror the beta channel too (review MED — SCFResults emits
      // scf_eigenvalues_b/scf_fock_b in the nested object, but only the alpha
      // channel was surfaced at top level, so the .out summary never showed
      // beta). Guarded on presence: closed-shell runs omit them.
      if (results_["scf"].contains("scf_eigenvalues_b"))
        results_["scf_eigenvalues_b"] = results_["scf"]["scf_eigenvalues_b"];
      if (results_["scf"].contains("scf_fock_b"))
        results_["scf_fock_b"] = results_["scf"]["scf_fock_b"];
      results_["convergence_info"] = results_["convergence"];
      results_["metadata"] = {{"mpi_size", world_.size()},
          {"nthreads", ThreadPool::size() + 1}, {"clock_scope", "driver_rank"},
          {"elapsed_time", run_timer.seconds()}};
      if constexpr (std::is_same_v<Calc, SCF>)
        results_["protocol"] = {{"threshold", FunctionDefaults<3>::get_thresh()},
                                 {"k", FunctionDefaults<3>::get_k()}};

      // Transitional handoff from the existing engines. Do not infer a stop
      // from legacy threshold stamps when moldft used explicit criteria.
      auto &cr = std::get<2>(scf_results);
      if (!reference->amo.empty()) {
        cr.set_converged_thresh(reference->converged_for_thresh);
        cr.set_converged_dconv(reference->converged_for_dconv);
        results_["convergence"] = cr.to_json();
        results_["convergence_info"] = results_["convergence"];
      }
      RestartMetadata precision;
      precision.converged_for_thresh = cr.converged_for_thresh;
      precision.converged_for_dconv = cr.converged_for_dconv;
      const bool qualified = precision.is_converged_to(threshold, density_limit);
      outcome_ = {qualified, qualified ? "converged" : "criteria_unmet"};
      if (reference->last_calculation_outcome)
        outcome_ = *reference->last_calculation_outcome;
      results_["outcome"] = {{"complete", outcome_.complete}, {"reason", outcome_.reason}};

      // write the checkpoint file atomically (tmp write + rename) so a crash
      // or ENOSPC mid-write cannot truncate a previously-good checkpoint and
      // brick the next restart. See defect-1 in the raman thread brief.
      // moldft writes none: its ground state reports in results.json and is
      // reused from its node, and nothing reads moldft.calc_info.json. The
      // nemo reference still decides its reuse from nemo.calc_info.json.
      std::string write_error;
      if (world_.rank() == 0 && !std::is_same_v<Calc, SCF>) {
        const std::string tmp = ckpt + ".tmp";
        try {
          std::ofstream ofs(tmp);
          ofs.exceptions(std::ios::failbit | std::ios::badbit);
          ofs << madness::saved_state::records::finite_or_null(results_).dump(4);
          ofs.close();
          std::filesystem::rename(tmp, ckpt);
          print("Written checkpoint file: ", ckpt);
        } catch (const std::exception &error) {
          std::error_code ec;
          std::filesystem::remove(tmp, ec);
          write_error = "Failed to write SCF checkpoint report " + ckpt + ": " + error.what();
        }
      }
      world_.gop.broadcast_serializable(write_error, 0);
      if (!write_error.empty()) throw std::runtime_error(write_error);
    }
  }

  // std::shared_ptr<SCFApplicationT> scf_app =
  // std::dynamic_pointer_cast<SCFApplicationT>(reference_.shared_from_this());

  /// Publish this SCF step's typed outputs for downstream steps: the live
  /// engine (only when it is an SCF — nemo's Calc is Nemo and stays on the
  /// build-time capture path), the converged molecule, and the restartdata
  /// archive path. See StepContext / ARCHITECTURE_ROADMAP change 1.
  void publish_to_context(StepContext &ctx) override {
    if constexpr (std::is_same_v<Calc, SCF>) {
      ctx.reference = calc(); // shared_ptr<SCF>
    } else if constexpr (std::is_base_of_v<Nemo, Calc>) {
      // The nemo-based ground state used by the cc2/cis/oep chains. NOT also
      // published as ctx.reference: that field means "a standalone SCF engine",
      // and re-pointing it at a Nemo's inner SCF would change what
      // ResponseApplication consumes.
      ctx.nemo_reference = calc(); // shared_ptr<Nemo>
    }
    // Publish the geometry this step actually ran at. The natom() guard matters:
    // a producer that leaves SCFResults::scf_molecule unset would otherwise
    // publish a DEFAULT-CONSTRUCTED empty Molecule, and a consumer that assigns
    // ctx.molecule straight into its params (as ResponseApplication does) would
    // wipe its geometry. params_'s Molecule is the correct fallback -- on the
    // Ok/ReloadOnly path run() has already refreshed it from the checkpoint.
    if (results_.contains("molecule")) {
      try {
        Molecule m;
        m.from_json(results_["molecule"]);
        if (m.natom() > 0)
          ctx.molecule = std::move(m);
        else
          ctx.molecule = params_.get<Molecule>();
      } catch (...) {
        // leave ctx.molecule unset -> downstream falls back to input geometry
      }
    }
    // Record the restartdata archive location (absolute) so a downstream step
    // can restart from this ground state without relying on the cwd.
    try {
      const auto &cp = params_.get<CalculationParameters>();
      const std::filesystem::path dir =
          calc()->work_dir.empty() ? std::filesystem::current_path()
                                    : std::filesystem::path(calc()->work_dir);
      if constexpr (std::is_same_v<Calc, SCF>)
        ctx.archives["restartdata"] = scf_checkpoint_archive(world_, *calc());
      else
        ctx.archives["restartdata"] = dir / (cp.prefix() + ".restartdata");
    } catch (...) {
      // best-effort; absence just means downstream restart discovery falls back
    }
  }

  [[nodiscard]] nlohmann::json results() const override { return results_; }

  [[nodiscard]] std::optional<CalculationOutcome> outcome() const override { return outcome_; }

private:
  /// A file a refused launch may write, as it was before the launch: its text
  /// and time stamp, or none.
  struct KeptFile {
    std::filesystem::path path;
    std::optional<std::string> text;
    std::filesystem::file_time_type time;
  };

  /// Put a file a refused launch may have written back as it was: removed when
  /// there was none, rewritten only when its text differs, and then given its
  /// old time stamp, so the run folder is left as the launch found it.
  static void put_back(const KeptFile &file) {
    std::error_code ec;
    if (!file.text) {
      std::filesystem::remove(file.path, ec);
      return;
    }
    if (std::filesystem::is_regular_file(file.path, ec)) {
      std::ifstream in(file.path, std::ios::binary);
      if (std::string(std::istreambuf_iterator<char>(in), {}) == *file.text) {
        // Same text: only a write of the same bytes can have moved the time.
        std::filesystem::last_write_time(file.path, file.time, ec);
        return;
      }
    }
    std::ofstream(file.path, std::ios::binary | std::ios::trunc) << *file.text;
    std::filesystem::last_write_time(file.path, file.time, ec);
  }

  // Returns true iff the checkpoint's stored geometry matches the requested
  // molecule's nuclear framework. Compares only atoms (element + position via
  // Atom::operator==), NOT derived quantities (rcut/field/pointgroup/
  // parameters), which can differ on a JSON round-trip and would otherwise
  // force spurious recomputes.
  bool checkpoint_geometry_matches(const nlohmann::json &j) const {
    const nlohmann::json *molj = nullptr;
    if (j.contains("molecule"))
      molj = &j.at("molecule");
    else if (j.contains("scf") && j["scf"].contains("molecule"))
      molj = &j["scf"].at("molecule");
    if (!molj)
      return true; // nothing to compare against -> don't block reuse
    Molecule ckpt_mol;
    try {
      ckpt_mol.from_json(*molj);
    } catch (...) {
      return true; // can't parse -> let other validation decide
    }
    return same_nuclear_framework(params_.get<Molecule>(), ckpt_mol);
  }

  /// what operator this checkpoint's numbers are a solution OF
  ///
  /// The molecule alone does not identify a calculation. Changing `xc` in place
  /// and rerunning is an everyday thing to do, and the geometry, the thresholds
  /// and the archive are all still valid for it -- so without this the cached
  /// results passed every test valid() applies and the engine was never built.
  /// `localize` is included because it selects the orbitals the eigenvalues and
  /// the Fock matrix in this file describe, even though it leaves the energy
  /// alone.
  nlohmann::json checkpoint_hamiltonian() const {
    const auto &cp = params_.get<CalculationParameters>();
    nlohmann::json h;
    h["xc"] = cp.xc();
    h["localize"] = cp.localize_method();
    // an added/removed/re-parameterized dispersion correction shifts the total
    // energy without touching the orbitals, so a checkpoint written without it
    // would otherwise be reused and its energy reported as this run's answer
    h["dispersion"] = cp.dispersion();
    h["dispersion_functional"] = cp.dispersion_functional();
    h["dispersion_atm"] = cp.dispersion_atm();
    const auto &mol = params_.get<Molecule>();
    h["pure_ae"] = mol.parameters.pure_ae();
    h["psp_calc"] = mol.parameters.psp_calc();
    h["psp_file"] = mol.parameters.psp_file();
    if constexpr (!std::is_same_v<Calc, SCF>) {
      // Same spelling SCF::restart_ncf uses, so the checkpoint and the
      // restartdata header agree on what "the same ncf" means.
      const auto ncf = params_.get<Nemo::NemoCalculationParameters>().ncf();
      h["ncf"] = ncf.first + ":" + std::to_string(ncf.second);
    }
    return h;
  }

  /// true if the checkpoint solves the operator this run is asking about
  ///
  /// A checkpoint with no `hamiltonian` block was written by a build that did
  /// not record one, so what it solved cannot be established. That is treated as
  /// a mismatch rather than waved through: the failure being guarded against is
  /// a wrong energy reported as this run's answer, and the cost of being wrong
  /// here is one recompute that then writes the block. This is deliberately
  /// stricter than checkpoint_geometry_matches(), which waves through what it
  /// cannot parse -- there a mismatch merely wastes work, here it is silent.
  bool checkpoint_hamiltonian_matches(const nlohmann::json &j) const {
    if (!j.contains("hamiltonian"))
      return false;
    return j.at("hamiltonian") == checkpoint_hamiltonian();
  }

  World &world_;

  PreRunHook pre_run_hook_;
  Library lib_; // owns shared_ptr<Engine>
  SCFResultsTuple scf_results;
  CalculationOutcome outcome_;
};


/**
 * @brief Wrapper application to run the molresponse workflow
 *        via the molresponse_lib::run_response function.
 */
template <typename Library> class ResponseApplication : public Application {
public:
  /**
   * @param world   MADNESS world communicator
   * @param params  Unified Params containing ResponseParameters & Molecule
   * @param ref_dir   Directory of precomputed ground-state (SCF) outputs
   */
  ResponseApplication(World &world, Params params,
                      std::shared_ptr<SCF> reference)
      : Application(std::move(params)),
        world_(world),
        reference_(std::move(reference)) {}

  [[nodiscard]] std::string application_name() const override { return Library::label(); }

  // print parameters
  void print_parameters(World &world) const override {
    if (world.rank() == 0)
      params_.get<ResponseParameters>().print(ResponseParameters::tag, "end");
  }

  /// Prefer the ground-state reference published by the upstream SCF step over
  /// the one captured at build time. Also adopt an upstream (optimized/
  /// displaced) geometry so response runs AT the geometry the chain computed.
  /// (ARCHITECTURE_ROADMAP change 1 acceptance.)
  void consume_context(const StepContext &ctx) override {
    if (ctx.reference)
      reference_ = ctx.reference;
    if (ctx.molecule)
      params_.get<Molecule>() = *ctx.molecule;
  }

  /**
   * @brief Execute response + property workflow, writing into workdir/response
   */
  void run(const std::filesystem::path &workdir) override {
    iteration::ElapsedTimer<> run_timer;
    // create a namespaced subdirectory for response outputs
    PathManager pm(workdir, shared_run_root_.empty() ? Library::label() : "response");
    pm.create();
    {
      ScopedCWD scwd(pm.dir());

      auto res = Library::run_response(world_, params_, reference_, pm.dir());

      // The run's times, as the SCF task carries them, for the wall-time
      // lines at the end of the log. Every response value is in results.json.
      metadata_ = std::move(res.metadata);
      metadata_["elapsed_time"] = run_timer.seconds();
      metadata_["mpi_size"] = world_.size();
      metadata_["nthreads"] = ThreadPool::size() + 1;
      metadata_["clock_scope"] = "driver_rank";
    }
  }

  /**
   * @brief Return a JSON fragment summarizing results
   */
  [[nodiscard]] nlohmann::json results() const override {
    return {{"type", "response"},
            {"metadata", metadata_}};
  }

private:
  World &world_;
  nlohmann::json metadata_;
  std::shared_ptr<SCF> reference_;
};

class CC2Application : public Application, public CC2 {
public:
  explicit CC2Application(World &w, const Params &p,
                          const std::shared_ptr<Nemo> &reference)
      : Application(p),
        CC2(w, p.get<CCParameters>(), p.get<TDHFParameters>(), p.get<LowRankFunctionParameters>(), reference),
        world_(w), reference_(reference) {}

  // print_parameters
  void print_parameters(World &world) const override {
    if (world.rank() == 0)
      params_.get<CCParameters>().print(CCParameters::tag, "end");
  }

  /// Verify-only participation in the StepContext dataflow: this step's engine
  /// was built from a reference captured at workflow-assembly time and cannot be
  /// re-pointed. See check_context_matches_reference.
  void consume_context(const StepContext &ctx) override {
    check_context_matches_reference(ctx, *reference_, "cc2", world_);
  }

  void run(const std::filesystem::path &workdir) override {
    // 1) set up a namedspaced directory for this run
    std::string label = "cc2";
    PathManager pm(workdir, label);
    pm.create();
    world_.gop.fence();
    {
      ScopedCWD scwd(pm.dir());
      if (world_.rank() == 0) {
        std::cout << "Running CC2 in " << pm.dir() << std::endl;
      }

      // 2) define the "checkpoint" file
      auto ckpt = label + "_results.json";
      print("cc checkpoint file", ckpt);
      if (std::filesystem::exists(ckpt)) {
        if (world_.rank() == 0) {
          std::cout << "Found checkpoint file: " << ckpt << std::endl;
        }
        // read the checkpoint file
        std::ifstream ifs(ckpt);
        ifs >> results_;
        ifs.close();

        // bool ok = true;
        // bool needEnergy = true;
        // if (needEnergy && !results_.contains("energy"))
        //   ok = false;
      }

      auto rel = std::filesystem::relative(reference_->work_dir, pm.dir());
      if (world_.rank() == 0) {
        std::cout << "Running cc2 calculation in: " << pm.dir() << std::endl;
        std::cout << "Ground state archive: " << reference_->work_dir
                  << std::endl;
        std::cout << "Relative path: " << rel << std::endl;
      }

      results_ = this->solve();
    }
  }

  nlohmann::json results() const override { return results_; }

private:
  World &world_;
  const std::shared_ptr<Nemo> reference_;
};

class TDHFApplication : public Application, public TDHF {
public:
  explicit TDHFApplication(World &w, const Params &p,
                           const std::shared_ptr<Nemo> &reference)
      : Application(p), TDHF(w, p.get<TDHFParameters>(), reference), world_(w),
        reference_(reference) {}

  // print_parameters
  void print_parameters(World &world) const override {
    if (world.rank() == 0)
      params_.get<TDHFParameters>().print(TDHFParameters::tag, "end");
  }

  /// Verify-only participation in the StepContext dataflow: this step's engine
  /// was built from a reference captured at workflow-assembly time and cannot be
  /// re-pointed. See check_context_matches_reference.
  void consume_context(const StepContext &ctx) override {
    check_context_matches_reference(ctx, *reference_, "cis", world_);
  }

  void run(const std::filesystem::path &workdir) override {
    // 1) set up a namedspaced directory for this run
    PathManager pm(workdir, "tdhf");
    pm.create();
    world_.gop.fence();
    {
      ScopedCWD scwd(pm.dir());
      if (world_.rank() == 0) {
        std::cout << "Running CIS in " << pm.dir() << std::endl;
      }

      // we could dump params_ to JSON and pass as argv if desired…
      try {
        const double time_scf_start = wall_time();
        this->prepare_calculation();
        const double time_scf_end = wall_time();
        if (world_.rank() == 0)
          printf(" at time %.1f\n", wall_time());

        const double time_cis_start = wall_time();
        std::vector<CC_vecfunction> roots = this->solve_cis();
        const double time_cis_end = wall_time();
        if (world_.rank() == 0)
          printf(" at time %.1f\n", wall_time());

        if (world_.rank() == 0) {
          std::cout << std::setfill(' ');
          std::cout << "\n\n\n";
          std::cout << "--------------------------------------------------\n";
          std::cout << "MRA-CIS ended \n";
          std::cout << "--------------------------------------------------\n";
          std::cout << std::setw(25) << "time scf" << " = "
                    << time_scf_end - time_scf_start << "\n";
          std::cout << std::setw(25) << "time cis" << " = "
                    << time_cis_end - time_cis_start << "\n";
          std::cout << "--------------------------------------------------\n";
        }
        auto j = this->analyze(roots);
        // funnel through CISResults to make sure we have the right format
        CISResults results(j);
        results_ = results.to_json();
      } catch (std::exception &e) {
        // Do not silently swallow: record the failure so the emitted
        // calc_info.json reflects it instead of looking like a clean run.
        if (world_.rank() == 0) {
          print("==================================================");
          print("CIS calculation FAILED with an exception:");
          print(e.what());
          print("==================================================");
        }
        results_["status"] = "failed";
        results_["error"] = e.what();
      }
    }
  }

  nlohmann::json results() const override { return results_; }

private:
  World &world_;
  std::shared_ptr<Nemo> reference_;
  std::filesystem::path ref_dir_;
};

class OEPApplication : public Application, public OEP {
public:
  explicit OEPApplication(World &w, const Params &p,
                          const std::shared_ptr<Nemo> &reference)
      : Application(p), OEP(w, p.get<OEP_Parameters>(), reference), world_(w),
        reference_(reference) {}

  // print_parameters
  void print_parameters(World &world) const override {
    if (world.rank() == 0)
      params_.get<OEP_Parameters>().print(OEP_Parameters::tag, "end");
  }

  /// Verify-only participation in the StepContext dataflow: this step's engine
  /// was built from a reference captured at workflow-assembly time and cannot be
  /// re-pointed. See check_context_matches_reference.
  void consume_context(const StepContext &ctx) override {
    check_context_matches_reference(ctx, *reference_, "oep", world_);
  }

  void run(const std::filesystem::path &workdir) override {
    // 1) set up a namedspaced directory for this run
    PathManager pm(workdir, "oep");
    pm.create();
    world_.gop.fence();
    {
      ScopedCWD scwd(pm.dir());
      if (world_.rank() == 0) {
        std::cout << "Running OEP in " << pm.dir() << std::endl;
      }

      // 2) define the "checkpoint" file
      std::string label = "oep";
      auto ckpt = label + "_results.json";
      print("cc checkpoint file", ckpt);
      if (std::filesystem::exists(ckpt)) {
        if (world_.rank() == 0) {
          std::cout << "Found checkpoint file: " << ckpt << std::endl;
        }
        // read the checkpoint file
        std::ifstream ifs(ckpt);
        nlohmann::json j;
        ifs >> j;
        ifs.close();
      }

      // we could dump params_ to JSON and pass as argv if desired…
      try {
        const double time_scf_start = wall_time();
        this->value();
        const double time_scf_end = wall_time();
        if (world_.rank() == 0)
          printf(" at time %.1f\n", wall_time());

        if (world_.rank() == 0) {
          std::cout << std::setfill(' ');
          std::cout << "\n\n\n";
          std::cout << "--------------------------------------------------\n";
          std::cout << "MRA-OEP ended \n";
          std::cout << "--------------------------------------------------\n";
          std::cout << std::setw(25) << "time scf" << " = "
                    << time_scf_end - time_scf_start << "\n";
          std::cout << "--------------------------------------------------\n";
        }
        results_ = this->analyze();
      } catch (std::exception &e) {
        // Do not silently swallow: record the failure so the emitted
        // calc_info.json reflects it instead of looking like a clean run.
        if (world_.rank() == 0) {
          print("==================================================");
          print("OEP calculation FAILED with an exception:");
          print(e.what());
          print("==================================================");
        }
        results_["status"] = "failed";
        results_["error"] = e.what();
      }
    }
  }

  nlohmann::json results() const override { return results_; }

private:
  World &world_;
  std::shared_ptr<Nemo> reference_;

  // double energy_;
  // std::optional<Tensor<double>> dipole_;
  // std::optional<Tensor<double>> gradient_;
  // std::optional<real_function_3d> density_;
};

inline NextAction decide_next_action(bool at_protocol, bool archive_needed,
                                     bool archive_exists,
                                     bool all_properties_computed,
                                     bool restart_exists) {
  // We must recompute if any of these are true:
  const bool must_redo =
      !at_protocol // not at final protocol
      ||
      (archive_needed && !archive_exists) // user wants archive but it's missing
      || !all_properties_computed;        // a requested prop is missing

  if (!must_redo) {
    // We’re at final protocol, have all requested props, and either
    // the archive is present or not required.
    // If the archive isn't there but also not required, it's just a reload.
    if (!archive_exists && !archive_needed)
      return NextAction::ReloadOnly;
    return NextAction::Ok;
  }

  // We need work; decide between Restart vs Redo:
  return restart_exists ? NextAction::Restart : NextAction::Redo;
}

template <typename SCFParams>
NextAction valid(World &world, const SCFResultsTuple &results,
                 const SCFParams &params) {
  // Take a copy of the parameters. The 4th element (OptimizationResults) is
  // deliberately not bound: an SCF task no longer optimizes, so there is
  // nothing of it to validate here.
  auto [sr, pr, cr, optr_unused] = results;
  (void)optr_unused;

  // Required convergence for "final" protocol
  const auto vthresh = params.protocol().back(); // final protocol
  const auto vdconv = params.dconv();
  const bool archive_needed = params.save();

  // Requested outputs
  const bool need_energy = true;
  const bool need_dipole = params.dipole();
  const bool need_gradient = params.derivatives();

  if (world.rank() == 0) {
    print("Validating SCF results:");
    print(" Required protocol threshold: ", vthresh);
    print(" Required density convergence: ", vdconv);
    print(" Archive needed: ", archive_needed);
    print(" Need energy: ", need_energy);
    print(" Need dipole: ", need_dipole);
    print(" Need gradient: ", need_gradient);
  }

  // Files/paths
  const std::string archivename = params.prefix();
  const auto restart_path =
      std::filesystem::path(archivename + ".restartdata.00000");
  const bool archive_exists = std::filesystem::exists(restart_path);
  if (world.rank() == 0) {
    print("Restart file: ", restart_path.string());
  }

  // State in resultout the threshold refinement.
  //
  // "at least as good as requested", not "exactly equal": these are thresholds,
  // and exact float equality on them made a run converged to 1e-6 look invalid
  // against a request for 1e-6 whenever the two were computed differently.
  const bool at_protocol =
      (cr.converged_for_thresh <= vthresh && cr.converged_for_dconv <= vdconv);

  const auto pjson = sr.properties.to_json();
  const bool energy_ok = pjson.contains("energy");
  const bool dipole_ok = pjson.contains("dipole");
  const bool gradient_ok = pjson.contains("gradient");

  if (world.rank() == 0) {
    print("at_protocol: ", at_protocol);
    print("archive_needed: ", archive_needed);
    print("archive_exists: ", archive_exists);
    print("energy_ok: ", energy_ok);
    print("dipole_ok: ", dipole_ok);
    print("gradient_ok: ", gradient_ok);
  }

  // Only require props the user asked for
  const bool all_properties_computed = (need_energy ? energy_ok : true) &&
                                       (need_dipole ? dipole_ok : true) &&
                                       (need_gradient ? gradient_ok : true);

  // NB: no geometry-optimization validity test here any more. An SCF task no
  // longer optimizes anything -- that is qcapp::OptimizeDriver's job, and it
  // keeps no checkpoint of its own to validate (the optimizer's hessian and
  // step history are not persisted, so an interrupted optimization restarts
  // from the input geometry while the SCF underneath still restarts per
  // geometry as usual).

  // Decide action
  const bool must_redo = !at_protocol || (archive_needed && !archive_exists) ||
                         !all_properties_computed;

  // if we don't need to redo, we can either reload or return ok
  if (!must_redo)
    return (!archive_exists && !archive_needed) ? NextAction::ReloadOnly
                                                : NextAction::Ok;

  if (world.rank() == 0) {
    print("at_protocol: ", at_protocol);
    print("archive_needed: ", archive_needed);
    print("archive_exists: ", archive_exists);
    print("all_properties_computed: ", all_properties_computed);
  }
  // with we need to redo we can restart from the exisiting archive
  return archive_exists ? NextAction::Restart : NextAction::Redo;
}

/// The ground state's energy and gradient at a geometry: the one source a
/// madqc geometry optimization follows (`followed: ground_state` in
/// results.json). MolOpt calls only this. Each new geometry runs the shared
/// ground state (run_scf) in the run folder. From the second geometry on it
/// starts from the previous geometry's orbitals (a `previous_geometry` seed),
/// and its save replaces the previous geometry's state, so the folder ends as
/// the point of the last geometry solved. A repeated geometry is not solved
/// again. Collective.
///
/// Every save carries the optimization's record (SavedOptimization, SCFRun.h):
/// `start`, the input geometry; `geometry`, the geometries solved so far;
/// `step`, the optimizer step a continuation starts at there, and
/// `previous_step`, the step before it. A launch that continues a saved
/// optimization (`continued`) starts at its geometry, with its step before.
class GroundStateGeometry : public GeometryTarget {
public:
  /// One optimizer step: where the optimizer took the gradient, with the
  /// energy and the projected gradient there.
  struct Step {
    int step = 0;
    Tensor<double> coordinates, gradient;
    double energy = 0.0;
  };

  GroundStateGeometry(World &world, SCF &scf, const MolOpt &optimizer, nlohmann::json start,
                      const std::optional<SavedOptimization> &continued)
      : world_(world), scf_(scf), optimizer_(optimizer), start_(std::move(start)) {
    if (!continued) return;
    const auto &record = continued->record;
    geometry_offset_ = record.at("geometry").get<int>() - 1;
    continued_from_step_ = record.at("step").get<int>();
    if (record.contains("previous_step")) steps_.push_back(step_from_record(record.at("previous_step")));
  }

  /// Where MolOpt starts: the continued step, with the step before it.
  [[nodiscard]] OptimizationStart optimizer_start() const {
    OptimizationStart start;
    if (!continued_from_step_) return start;
    start.step = *continued_from_step_;
    if (!steps_.empty()) {
      start.previous = true;
      start.previous_energy = steps_.front().energy;
      start.previous_coordinates = copy(steps_.front().coordinates);
      start.previous_gradient = copy(steps_.front().gradient);
    }
    return start;
  }

  /// The step this launch continued from; none for a new optimization.
  [[nodiscard]] std::optional<int> continued_from_step() const { return continued_from_step_; }

  double value(const Tensor<double> &x) override { return evaluate(x, false, false); }

  void energy_and_gradient(const Molecule &molecule, double &energy,
                           Tensor<double> &gradient) override {
    energy = evaluate(molecule.get_all_coords().flat(), true, true);
    gradient = copy(gradient_);
  }

  /// The energy and gradient at the final geometry, after the optimizer
  /// stopped: not an optimizer step.
  double final_point(const Molecule &molecule, Tensor<double> &gradient) {
    const double energy = evaluate(molecule.get_all_coords().flat(), true, false);
    gradient = copy(gradient_);
    return energy;
  }

  /// One item per geometry solved in this launch, in order: `geometry` (from
  /// 1, counted over the whole optimization), `step` (the optimizer iteration,
  /// from 0, when the optimizer took its gradient there; absent for a
  /// line-search point), `energy`, `max_gradient` (the largest component of the
  /// gradient the optimizer tests, translations and rotations projected out;
  /// with `step`), `updates` (ground-state updates this geometry used; 0 for a
  /// reused saved state) and `status`.
  [[nodiscard]] const nlohmann::json &geometries() const { return geometries_; }

  /// Each optimizer step, in order; a continued launch's first is the saved
  /// step before the one it continued from.
  [[nodiscard]] const std::vector<Step> &steps() const { return steps_; }

  /// The largest projected gradient component at the last geometry evaluated
  /// with its gradient.
  [[nodiscard]] double last_max_gradient() const { return last_max_gradient_; }

private:
  double evaluate(const Tensor<double> &x, bool with_gradient, bool step) {
    namespace cp = saved_state;
    const bool solved_here = solved_ && x.size() == coords_.size() && (x - coords_).absmax() == 0.0;
    if (!solved_here) {
      std::optional<PreviousGeometrySeed> seed;
      if (solved_) {
        // Saved states of other kinds belong to the geometry that is left.
        // When the optimization can follow states other than the ground state,
        // this stop becomes: carry those states forward as seeds.
        const auto others = saved_states_of_other_kinds(world_, scf_checkpoint_directory(scf_));
        std::string names;
        for (const auto &name : others) names += (names.empty() ? "" : ", ") + name;
        cp::records::require(others.empty(),
                             "the geometry changes, and this run folder holds saved states of the old geometry "
                             "that the optimization does not carry forward: " + names);
        seed = previous_geometry_seed(world_, scf_, geometry_offset_ + static_cast<int>(geometries_.size()));
      }
      scf_.molecule.set_all_coords(x.reshape(static_cast<long>(scf_.molecule.natom()), 3));
      // Where the optimization stands here, for a continuation: the step it
      // would continue as, and the last step taken before it.
      const int geometry = geometry_offset_ + static_cast<int>(geometries_.size()) + 1;
      nlohmann::json record{{"start", start_}, {"geometry", geometry},
                            {"step", steps_.empty() ? 0 : steps_.back().step + 1}};
      if (!steps_.empty()) record["previous_step"] = step_record(steps_.back());
      std::size_t updates = 0;
      energy_ = run_scf(world_, scf_, seed ? &*seed : nullptr, &updates, &record);
      coords_ = copy(x);
      solved_ = true;
      gradient_.clear();
      geometries_.push_back({{"geometry", geometry}, {"energy", energy_},
                             {"updates", updates}, {"status", "complete"}});
    }
    if (with_gradient && gradient_.size() == 0) {
      cp::records::require(scf_.last_calculation_outcome && scf_.last_calculation_outcome->complete,
                           "geometry " + std::to_string(geometries_.size()) +
                               ": the ground state did not meet its criteria, so it has no gradient");
      functionT rho = scf_.make_density(world_, scf_.aocc, scf_.amo);
      if (scf_.param.spin_restricted()) rho.scale(2.0);
      else if (scf_.param.have_beta()) rho.gaxpy(1.0, scf_.make_density(world_, scf_.bocc, scf_.bmo), 1.0);
      gradient_ = scf_.derivatives(world_, rho);
      projected_ = inner(optimizer_.make_projector(scf_.molecule), gradient_);
      last_max_gradient_ = projected_.absmax();
      geometries_.back()["max_gradient"] = last_max_gradient_;
    }
    if (step) {
      auto &item = geometries_.back();
      if (!item.contains("step")) {
        const int index = steps_.empty() ? 0 : steps_.back().step + 1;
        item["step"] = index;
        steps_.push_back({index, copy(coords_), copy(projected_), energy_});
      }
    }
    return energy_;
  }

  static nlohmann::json tensor_list(const Tensor<double> &t) {
    const Tensor<double> flat = copy(t).flat();
    nlohmann::json values = nlohmann::json::array();
    for (long i = 0; i < flat.size(); ++i) values.push_back(flat[i]);
    return values;
  }
  static Tensor<double> tensor_from_list(const nlohmann::json &values) {
    Tensor<double> t(static_cast<long>(values.size()));
    for (long i = 0; i < t.size(); ++i) t[i] = values.at(i).get<double>();
    return t;
  }
  static nlohmann::json step_record(const Step &s) {
    return {{"step", s.step}, {"energy", s.energy}, {"coordinates", tensor_list(s.coordinates)},
            {"gradient", tensor_list(s.gradient)}};
  }
  static Step step_from_record(const nlohmann::json &r) {
    return {r.at("step").get<int>(), tensor_from_list(r.at("coordinates")), tensor_from_list(r.at("gradient")),
            r.at("energy").get<double>()};
  }

  World &world_;
  SCF &scf_;
  const MolOpt &optimizer_;
  nlohmann::json start_;
  int geometry_offset_ = 0;
  std::optional<int> continued_from_step_;
  bool solved_ = false;
  Tensor<double> coords_, gradient_, projected_;
  double energy_ = 0.0, last_max_gradient_ = 0.0;
  nlohmann::json geometries_ = nlohmann::json::array();
  std::vector<Step> steps_;
};

/// The `geometry_optimization` property of the ground-state entry: one item per
/// geometry solved, the final geometry, and whether the optimization converged
/// and against which criteria. `converged` is MolOpt's verdict (it stops before
/// `maxiter` only when converged); `criteria` gives each test at the last step
/// as MolOpt makes it.
inline nlohmann::json geometry_optimization_property(const GroundStateGeometry &target,
                                                     const OptimizationResults &result,
                                                     const OptimizationParameters &op, bool converged) {
  const auto &steps = target.steps();
  nlohmann::json criteria = nlohmann::json::object();
  const auto criterion = [&](const char *name, double target_value, std::optional<double> reached) {
    nlohmann::json c{{"target", target_value}};
    if (reached) {
      c["reached"] = *reached;
      c["met"] = *reached < target_value;
    } else {
      c["met"] = false; // MolOpt does not test it at the first step
    }
    criteria[name] = c;
  };
  std::optional<double> energy_change, max_step;
  if (steps.size() > 1) {
    const auto &last = steps.back(), &before = steps[steps.size() - 2];
    energy_change = std::abs(last.energy - before.energy);
    max_step = (last.coordinates - before.coordinates).absmax();
  }
  criterion("energy_change", op.get_etol(), energy_change);
  criterion("max_step", op.get_xtol(), max_step);
  criterion("max_gradient", op.get_gtol(), result.max_gradient);
  // The coordinates are in the frame they were solved in: given as input, they
  // must not be centred and rotated again.
  auto final_geometry = result.final_geometry.to_json();
  final_geometry["parameters"]["no_orient"] = true;
  const bool all_met = criteria.at("energy_change").at("met").get<bool>() &&
                       criteria.at("max_step").at("met").get<bool>() &&
                       criteria.at("max_gradient").at("met").get<bool>();
  nlohmann::json property{
      {"value_type", "real"},
      {"units", {{"energy", "hartree"}, {"max_gradient", "hartree/bohr"}, {"final_geometry", "bohr"}}},
      {"followed", "ground_state"},
      {"converged", converged},
      {"steps", result.nsteps},
      {"criteria", criteria},
      {"gradient_precision", op.get_gradient_precision()},
      {"maxiter", op.get_maxiter()},
      {"final_energy", result.final_energy},
      {"max_gradient", result.max_gradient},
      {"final_geometry", final_geometry},
      {"values", target.geometries()}};
  // A launch that continued a saved optimization lists its own geometries,
  // from the one it continued at; the first says from which step.
  if (const auto from = target.continued_from_step(); from && !property.at("values").empty())
    property["values"][0]["continued_from_step"] = *from;
  if (converged) {
    // MolOpt also stops when the gradient is below its assumed precision.
    property["converged_by"] = all_met ? "criteria" : "gradient_precision";
    property["status"] = "complete";
  } else {
    property["status"] = "partial";
    property["availability"] = {
        {"converged", "the optimization stopped after " + std::to_string(op.get_maxiter()) +
                          " steps (maxiter) without meeting its criteria; final_geometry is the last geometry "
                          "reached"}};
  }
  return property;
}

struct moldft_lib {
  static constexpr const char *label() { return "moldft"; }

  explicit moldft_lib(std::string input_path = "mad.in")
      : input_path_(std::move(input_path)) {}

  vector<double> protocol;

  /// `--optimize`: run() optimizes the geometry on the ground state.
  bool optimize_geometry = false;

  using Calc = SCF;

  NextAction valid(World &world, const SCFResultsTuple &results,
                   const Params &params) {
    return ::valid(world, results, params.get<CalculationParameters>());
  }

  // expose the live engine
  std::shared_ptr<Calc> calc(World &world, const Params &params) {
    if (!calc_)
      initialize_(world, params); // create once
    return calc_;
  }

  static void print_parameters() { Calc::print_parameters(); }

  /// Rehydrate the engine when the checkpoint results are reused, so a
  /// downstream step gets a reference with orbitals rather than a bare
  /// freshly-constructed SCF. load_mos handles k-projection and the threshold
  /// itself; the protocol is set first to match the order Nemo::value uses.
  void reload(World &world, const Params &params) {
    auto scf = calc(world, params);
    scf->set_protocol<3>(world,
                         params.get<CalculationParameters>().protocol().back());
    scf->load_mos(world);
  }

  // params get's changed by SCF constructor
  SCFResultsTuple run(World &world, const Params &params,
                      const NextAction /*next_action*/) {
    const auto &molecule = params.get<Molecule>();
    const auto &params_copy = params;

    SCFResultsTuple results;
    auto &scf_res = std::get<0>(results);
    auto &prop_res = std::get<1>(results);
    auto &conv_res = std::get<2>(results);

    // NOTE: NextAction::Restart needs nothing done here. The engine reads the
    // restartdata header itself and decides whether to load, iterate or skip
    // (plan_restart); NextAction only says whether the engine has to run at all.
    auto scf = calc(world, params_copy);
    // An optimization for another calculation than the folder holds is
    // refused before this launch writes anything, the parameter echo included.
    if (optimize_geometry) (void)refuse_optimization(world, *scf);
    else refuse_without_optimization(world, *scf);
    // redirect any log files into outdir if needed…
    // Warm and fuzzy for the user
    if (world.rank() == 0) {
      print("\n\n");
      print(" MADNESS Hartree-Fock and Density Functional Theory Program");
      print(" ----------------------------------------------------------\n");
      print("\n");
      scf->molecule.print();
      print("\n");
      // D-097: the full parameter list (retired keys and unset sentinels
      // included) only in verbose output; otherwise it goes to a file beside
      // the run's other files, and one line names it.
      if (scf->param.print_level() >= 4) {
        scf->param.print(CalculationParameters::tag);
      } else {
        const std::string file = scf->param.prefix() + ".parameters.txt";
        std::ofstream(file) << scf->param.print_to_string();
        print(" calculation parameters written to", file,
              "(print_level 4 or more prints them here)\n");
      }
    }
    // Come up with an initial OK data map
    if (world.size() > 1) {
      scf->set_protocol<3>(world, 1e-4);
      scf->make_nuclear_potential(world);
      scf->initial_load_bal(world);
    }
    // vama
    scf->set_protocol<3>(world, scf->param.protocol()[0]);
    scf->dispersion.print_citation(world);
    double energy = 0.0;
    // An SCF task computes an energy at one geometry. Geometry optimization is
    // its own workflow task now -- `madqc --optimize --wf=scf`,
    // qcapp::OptimizeDriver in chem/Drivers.hpp -- which drives the same MolOpt
    // over the same MolecularEnergy target, derives its thresholds from the
    // `optimization` group, and publishes the optimized geometry downstream.
    // scf_res.is_opt stays false; the field and the OptimizationResults slot in
    // SCFResultsTuple remain because the driver fills them.
    MolecularEnergy E(world, *scf);
    scf->last_calculation_outcome.reset();
    scf_res.scf_molecule = molecule;

    Tensor<double> optimized_gradient;
    nlohmann::json optimization;
    if (optimize_geometry) {
      energy = optimize(world, *scf, params, optimized_gradient, optimization, std::get<3>(results));
      scf_res.scf_molecule = scf->molecule;
    } else {
      energy = E.value(scf->molecule.get_all_coords().flat());
    }
    // No engine report (<prefix>.calc_info.json): nothing reads it, and the
    // ground state reports in results.json.

    // total density: 2*rho_alpha when restricted, rho_alpha + rho_beta otherwise
    // (no beta term when nbeta == 0, e.g. a fully spin-polarized reference)
    functionT rho = scf->make_density(world, scf->aocc, scf->amo);
    if (scf->param.spin_restricted())
      rho.scale(2.0);
    else if (scf->param.have_beta())
      rho.gaxpy(1.0, scf->make_density(world, scf->bocc, scf->bmo), 1.0);

    // optionally compute gradient, dipole, etc.
    Tensor<double> grad;
    const bool complete = scf->last_calculation_outcome && scf->last_calculation_outcome->complete;
    if (complete && optimize_geometry) {
      grad = optimized_gradient;
      scf->e_data.add_gradient(grad);
      scf_res.properties.gradient = grad;
    } else if (complete && scf->param.derivatives()) {
      grad = scf->derivatives(world, rho);
      scf->e_data.add_gradient(grad);
      scf_res.properties.gradient = grad;
    }

    tensorT dip;
    if (complete && scf->param.dipole())
      dip = scf->dipole(world, rho);
    // atomic charges by the schemes of the population key (none: empty)
    const nlohmann::json pop = complete ? scf->population_analysis(world) : nlohmann::json{};
    report_scf_properties(world, *scf, dip, grad, pop);
    if (optimize_geometry)
      iteration::add_results_properties(world, scf_checkpoint_directory(*scf), "ground_state",
                                        {{"geometry_optimization", optimization}});
    if (not pop.empty())
      prop_res.populations = pop;

    scf->do_plots(world);

    // report what the SCF actually achieved, not what was requested -- taking
    // these from FunctionDefaults/param made an unconverged run checkpoint as
    // converged, so the next invocation skipped it.
    conv_res.set_converged_thresh(scf->converged_for_thresh);
    conv_res.set_converged_dconv(scf->converged_for_dconv);
    prop_res.energy = energy;
    prop_res.dipole = dip;
    prop_res.gradient = grad;

    scf_res.aeps = scf->aeps;
    scf_res.beps = scf->beps;
    scf_res.scf_dispersion_correction_energy =
        scf->dispersion.energy(world, scf->molecule);
    scf_res.uses_dftd3 = scf->dispersion.active();
#ifdef MADNESS_HAS_PCM
    scf_res.uses_pcm = (scf->pcm_param.solvent() != "none");
#else
    scf_res.uses_pcm = false;
#endif
#ifdef MADNESS_HAS_LIBXC
    scf_res.uses_libxc = scf->xc.uses_libxc_backend();
#else
    scf_res.uses_libxc = false;
#endif
    scf_res.properties = prop_res;

    return results;
  }

  /// The input geometry an optimization starts from, in the form its record
  /// keeps (SavedOptimization::record `start`): the atoms as the model
  /// compares them.
  static nlohmann::json optimization_start(const SCF &scf) {
    return {{"atoms", scf.molecule.electronic_settings().at("atoms")}};
  }

  /// Collective. The saved optimization this launch continues: the run
  /// folder's ground state was saved during an optimization that started
  /// from this input's geometry. None for a new optimization. Refused
  /// (records::Refused, nothing written) when the folder holds another
  /// calculation: an optimization from another starting geometry; the final
  /// geometry of an optimization saved without its record, at another geometry
  /// than the input's; or, for a new optimization, saved states of other
  /// kinds, which belong to the input geometry. A continuation keeps the
  /// states of other kinds: they belong to its current geometry, and the
  /// optimizer stops before it would move away from them. The rest of the
  /// model is compared by the ground state's own restart at the current
  /// geometry, as for any restart.
  static std::optional<SavedOptimization> refuse_optimization(World &world, const SCF &scf) {
    namespace cp = saved_state;
    const auto root = scf_checkpoint_directory(scf);
    if (auto saved = saved_optimization(world, root)) {
      if (saved->record.at("start") != optimization_start(scf))
        throw cp::records::Refused(
            "this run folder holds a geometry optimization that started from another geometry than this input's "
            "(states/ground_state, details.optimization.start). Use a new output prefix for this optimization.");
      return saved;
    }
    if (const auto refusal = optimization_start_refusal(world, root, scf.molecule); !refusal.empty())
      throw cp::records::Refused(refusal);
    if (const auto others = saved_states_of_other_kinds(world, root); !others.empty()) {
      std::string names;
      for (const auto &name : others) names += (names.empty() ? "" : ", ") + name;
      // When the optimization can follow states other than the ground state,
      // this stop becomes: carry those states forward as seeds.
      throw cp::records::Refused(
          "a geometry optimization moves the geometry, and this run folder holds saved states that belong to the "
          "input geometry and that the optimization does not carry forward: " + names +
          ". Use a new output prefix for the optimization.");
    }
    return std::nullopt;
  }

  /// Collective. Refuse (records::Refused, nothing written) a launch that
  /// does not ask for the optimization in a run folder whose ground state was
  /// saved during one: that state is the optimization's current geometry.
  static void refuse_without_optimization(World &world, const SCF &scf) {
    const auto saved = saved_optimization(world, scf_checkpoint_directory(scf));
    if (!saved) return;
    throw saved_state::records::Refused(
        "this run folder holds an optimized geometry: its ground state is geometry " +
        std::to_string(saved->record.at("geometry").get<int>()) +
        " of a geometry optimization, not the geometry of this input. A launch in this folder must ask for the "
        "optimization too: launch the same input with --optimize. It restarts the optimization, and a property "
        "block (for example --wf=response) then computes the properties at the optimized geometry. For a "
        "calculation at the input geometry, use a new output prefix.");
  }

  /// `--optimize`: MolOpt over the ground state in the shared run folder
  /// (GroundStateGeometry), with the optimizer settings of the `optimization`
  /// group. Leaves the engine at the final geometry, solved there, and returns
  /// its energy, its gradient and the `geometry_optimization` property. A
  /// launch for another calculation than the folder holds is refused before
  /// anything is written.
  static double optimize(World &world, SCF &scf, const Params &params, Tensor<double> &gradient,
                         nlohmann::json &property, OptimizationResults &result) {
    const auto start = optimization_start(scf);
    const auto continued = refuse_optimization(world, scf);
    // A continuation starts at the saved geometry, never at the input's.
    if (continued) {
      scf.molecule.set_all_coords(continued->molecule.get_all_coords());
      if (world.rank() == 0)
        print("\nGeometry optimization: continued at geometry " +
              std::to_string(continued->record.at("geometry").get<int>()) + " (optimizer step " +
              std::to_string(continued->record.at("step").get<int>()) + ") from its saved state");
    }

    // The protocol-derived energy and step defaults; values the deck sets win.
    auto op = params.get<OptimizationParameters>();
    op.set_protocol_defaults(params.get<CalculationParameters>().protocol().back());
    MADNESS_CHECK_THROW(!op.get_initial_hessian(),
                        "optimization: initial_hessian is not implemented for the optimizer -- MolOpt starts "
                        "from a mass-weighted diagonal guess. Remove the key rather than have it silently ignored");
    // The deck's print_level drives the optimizer: 3 (the default) -> 1.
    const int print_level = scf.param.print_level();
    const int molopt_print = (print_level >= 2) ? std::max(1, print_level - 2) : 0;
    MolOpt optimizer(op.get_maxiter(), op.get_maxstep(), op.get_etol(), op.get_gtol(), op.get_xtol(),
                     op.get_value_precision(), op.get_gradient_precision(),
                     (world.rank() == 0) ? molopt_print : 0, op.get_algopt());
    // MolOpt prints the projected gradient it tests; the raw table beside it
    // differs by the projected-out net force and only confuses.
    scf.suppress_raw_gradient_print = true;

    GroundStateGeometry target(world, scf, optimizer, start, continued);
    result = optimizer.optimize_app(scf.molecule, target, target.optimizer_start());
    // MolOpt stops before maxiter only when it converged.
    const bool converged = result.nsteps < op.get_maxiter();
    // Leave the engine at the final geometry, solved there (MolOpt may have
    // stepped past the last geometry it solved when it ran out of steps).
    const bool evaluated = !target.geometries().empty();
    result.final_energy = target.final_point(result.final_geometry, gradient);
    // A continuation already at maxiter took no step here: its gradient is
    // the one just evaluated.
    if (!evaluated) result.max_gradient = target.last_max_gradient();
    property = geometry_optimization_property(target, result, op, converged);
    if (world.rank() == 0) {
      print(converged ? "\nGeometry optimization converged after" : "\nGeometry optimization NOT converged after",
            result.nsteps, "steps; final energy", result.final_energy);
      result.final_geometry.print();
    }
    return result.final_energy;
  }

private:
  void initialize_(World &world, const Params &params) {
    // write mad.in if missing
    const auto &cp = params.get<CalculationParameters>();
    const auto &mol = params.get<Molecule>();

    world.gop.fence();
    std::string input_error;
    if (world.rank() == 0) {
      try {
        // should always overwrite for now

        json in;
        in["dft"] = cp.to_json_if_precedence("defined");
        in["molecule"] = mol.to_json_if_precedence("defined");
        // The `pcm` group has to make the same round trip as `dft`: the SCF is
        // rebuilt from this regenerated mad.in, so anything omitted here is
        // silently lost. Written unconditionally -- an empty `pcm/end` block is
        // harmless, and PCMParameters is inert unless dft's pcm_data is set.
        in["pcm"] = params.get<PCMParameters>().to_json_if_precedence("defined");
        // `prefix` must be carried explicitly. It is the one parameter that is
        // DERIVED from information the engine cannot recompute -- the name of
        // the original input file (ParameterManager.hpp) -- and this round trip
        // keeps only user-defined values. Without it the engine falls back to
        // the "mad" default and writes mad.restartdata, while valid() looks for
        // <prefix>.restartdata.00000: archive_exists is then always false and
        // the restart can never fire. Everything else that set_derived_values()
        // computes is re-derived identically by the SCF ctor.
        in["dft"]["prefix"] = cp.prefix();
        std::ostringstream text;
        write_json_to_input_file(in, {"dft", "pcm"}, text);
        mol.print_defined_only(text);
        // Rewritten only when it changes: a launch that is then refused
        // leaves an identical file untouched, time stamp included.
        std::string old_text;
        if (std::filesystem::is_regular_file(input_path_)) {
          std::ifstream in_file(input_path_, std::ios::binary);
          old_text.assign(std::istreambuf_iterator<char>(in_file), {});
        }
        if (old_text != text.str()) {
          std::ofstream ofs(input_path_);
          ofs.exceptions(std::ios::failbit | std::ios::badbit);
          ofs << text.str();
          ofs.close();
        }
      } catch (const std::exception& e) {
        input_error = "writing SCF input " + input_path_ + ": " + e.what();
      }
    }
    world.gop.broadcast_serializable(input_error, 0);
    if (!input_error.empty()) throw std::runtime_error(input_error);
    world.gop.fence();

    commandlineparser parser;
    parser.set_keyval_keep_case("input", input_path_);
    if (world.rank() == 0)
      ::print("input filename: ", parser.value("input"));

    FunctionDefaults<3>::set_pmap(pmapT(new LevelPmap<Key<3>>(world)));
    std::cout.precision(6);
    calc_ = std::make_shared<SCF>(world, read_scf_parameters(world, parser),
                                 Molecule(world, parser), PCMParameters(world, parser));
  }

  std::string input_path_;
  std::shared_ptr<Calc> calc_;
}; // namespace moldft_lib

struct nemo_lib {
  using Calc = Nemo;
  static constexpr const char *label() { return "nemo"; }

  std::shared_ptr<Calc> calc(World &world, const Params &params) {
    if (!nemo_)
      initialize_(world, params);
    return nemo_;
  }

  static NextAction valid(World &world, const SCFResultsTuple &results,
                   const Params &params) {
    // Take a copy of the parameters
    return ::valid(world, results, params.get<CalculationParameters>());
  }

  static void print_parameters() { Calc::print_parameters(); }

  /// Rehydrate the engine when the checkpoint results are reused, so downstream
  /// steps (cc2/cis/oep) get a reference with orbitals rather than a bare
  /// freshly-constructed Nemo. Goes through the engine's own no_compute path:
  /// Nemo::value then loads the MOs from the archive, builds the nuclear
  /// correlation factor via set_protocol, records coords_sum (so check_converged
  /// passes downstream) and skips the SCF iterations. Setting no_compute after
  /// construction is safe because it is read in value(), unlike `restart` which
  /// SCFApplication::run must set before the engine is built.
  void reload(World &world, const Params &params) {
    auto nm = calc(world, params);
    nm->get_calc()->param.set_user_defined_value("no_compute", true);
    nm->value(nm->molecule().get_all_coords());
  }

  SCFResultsTuple run(World &world, const Params &params,
                      NextAction action = NextAction::Redo) {
    SCFResultsTuple results;
    auto nm = calc(world, params);
    nm->get_calc()->work_dir = std::filesystem::current_path();

    nm->reset_calculation_cache();
    nm->value();
    PropertyResults pr = nm->analyze();
    // compute the hessian

    ConvergenceResults cr;
    cr.set_converged_thresh(nm->get_calc()->converged_for_thresh);
    cr.set_converged_dconv(nm->get_calc()->converged_for_dconv);

    SCFResults sr;
    sr.aeps = nm->get_calc()->aeps;
    sr.beps = nm->get_calc()->beps;
    sr.properties = pr;
    sr.scf_total_energy = nm->get_calc()->current_energy;
    sr.scf_dispersion_correction_energy = nm->get_calc()->dispersion.energy(
        world, nm->get_calc()->molecule);
    // The geometry this reference was solved at. Without it, results_["molecule"]
    // (and therefore the checkpoint and ctx.molecule) reports an empty molecule,
    // and checkpoint_geometry_matches compares 0 atoms against N and rejects
    // every nemo-path checkpoint -- so restarts always recomputed.
    sr.scf_molecule = nm->get_calc()->molecule;

    if (nm->get_nemo_param().hessian())
      sr.properties.vibrations =
          nm->hessian(nm->get_calc()->molecule.get_all_coords());
    results = {sr, pr, cr, OptimizationResults()};

    return results;
  }

private:
  void initialize_(World &world, const Params &params) {
    nemo_ = std::make_shared<Nemo>(
        world, params.get<CalculationParameters>(),
        params.get<Nemo::NemoCalculationParameters>(), params.get<Molecule>(),
        params.get<PCMParameters>());
  }

  std::shared_ptr<Calc> nemo_;
};
} // namespace madness
