#pragma once

#include "WorkflowInput.h"
#include <Drivers.hpp>
#include <ParameterManager.hpp>
#include <WorkflowBuilders.hpp>
#include <apps/molresponse/madqc_adapter.hpp>
#include <madness/chem/IterationOutput.h>
#include <madness/chem/ResultsSummary.hpp>
#include <madness/chem/RunFiles.h>
#include <madness/chem/SCFRun.h>
#include <madness/chem/StatesOverview.h>
#include <madness/chem/VizManifest.hpp>
#include <sstream>
#include <optional>

namespace madqc {

// Never silently start fresh beside, or read, a run folder an older version
// wrote. Validation finishes collectively before creating any run output.
inline void require_shared_run_layout(madness::World& world,
                                      const std::filesystem::path& root) {
  std::string error;
  if (world.rank() == 0) {
    try {
      if (std::filesystem::exists(root / ".madqc-layout-migration.json") ||
          std::filesystem::exists(root / "task_0" / "moldft"))
        error = "the run folder " + root.string() +
                " was written by an older version of madqc; use a new output prefix";
    } catch (const std::exception& e) { error = e.what(); }
  }
  world.gop.broadcast_serializable(error, 0);
  if (!error.empty()) throw std::runtime_error(error);
  madness::iteration::require_current_run_folder(world, root);
}


inline std::shared_ptr<SCFApplication<moldft_lib>>
make_scf_reference(madness::World &world, const Params &params) {
  auto reference = std::make_shared<SCFApplication<moldft_lib>>(world, params);
  // The ground state reads a Dalton seed only when its block says `seed
  // dalton`; the hook converts it into seeds/ground_state/ before the engine
  // decides where to start.
  const auto directory = molresponse_v3::effective_dalton_dir(params);
  if (params.get<CalculationParameters>().seed() == "dalton")
    reference->set_pre_run_hook(
        [directory](madness::World &w, const Params &p,
                    const std::filesystem::path &output,
                    const std::filesystem::path &run) {
          molresponse_v3::seed_gs_from_dalton_dir(w, p, output, run, directory);
        });
  return reference;
}

// One application-level driver. Workflow code owns dependencies; each engine
// retains its numerical state and solver implementation.
/// The run folder whose summary madqc prints at the end of the log, and the
/// verbosity that decides whether it prints. summary.txt itself is written
/// with results.json at every verbosity.
struct RunSummaryTarget {
  std::filesystem::path directory;
  madness::iteration::Verbosity verbosity = madness::iteration::Verbosity::silent;
  /// Wall time and citations, printed after the summary; empty until the
  /// workflow has finished.
  std::string wall_time_and_citations;
};

/// Rank zero. Print the summary of the run folder's results.json, the same
/// text as its summary.txt, when the verbosity asks for it.
inline void print_run_summary(madness::World &world,
                              const std::optional<RunSummaryTarget> &target) {
  namespace it = madness::iteration;
  if (world.rank() != 0 || !target ||
      !it::prints(target->verbosity, it::needed::run_summary))
    return;
  const auto path = target->directory / "results.json";
  if (!std::filesystem::exists(path))
    return;
  try {
    std::cout << "\n"
              << it::results_summary(madness::saved_state::detail::read_json(path))
              << target->wall_time_and_citations << std::flush;
  } catch (const std::exception &e) {
    madness::print("summary not printed:", e.what());
  }
}

/// Collective. Write <run>/states.json, the overview of the saved states, from
/// their archives (iteration::write_states_file). For information only: the
/// code never reads it. Nothing when the run folder has no saved states. A
/// failure to write it is reported, never fatal.
inline void write_states_overview(madness::World &world,
                                  const std::filesystem::path &run) {
  namespace it = madness::iteration;
  it::launch_write([&world, run] {
    if (world.rank() != 0 || !it::has_saved_states(run))
      return;
    try {
      it::write_states_file(run);
    } catch (const std::exception &e) {
      madness::print("states.json not written:", e.what());
    }
  });
}

/// `summary`, when given, is set to the run folder of a workflow that writes
/// results.json, before any work starts, so a failed run still prints it.
inline void run_workflow(madness::World &world,
                         const madness::commandlineparser &parser,
                         std::optional<RunSummaryTarget> *summary = nullptr) {
  using namespace madness;
  validate_workflow_input(world, parser);
  // Create workflow
  qcapp::Workflow wf;
  std::string user_workflow = "scf";
  if (parser.key_exists("workflow"))
    user_workflow = parser.value("workflow");
  else if (parser.key_exists("wf"))
    user_workflow = parser.value("wf");
  else if (parser.key_exists("w"))
    user_workflow = parser.value("w");

  if (world.rank() == 0) {
    print("input file  :", parser.value("input"));
    print("workflow    :", user_workflow);
    print("");
  }

  // read in all parameters from the input file and the command line
  // logic and interdependent parameter follow later
  Params pm(world, parser);
  const auto &scf_parameters = pm.get<CalculationParameters>();
  // A seed is read only when the input names it, and a seed's location key is
  // set only with the seed that names it. Checked once, before any work.
  if (const auto error = madness::seed_input_error(
          {scf_parameters.seed(), scf_parameters.nwfile(), scf_parameters.seed_file(),
           pm.get<IOParameters>().dalton_dir(), pm.get<ResponseParameters>().seed(), {}});
      !error.empty())
    throw std::runtime_error(error);
  const bool shared_scf = user_workflow == "scf" || user_workflow == "response";
  // `--optimize --wf=scf` optimizes on the shared ground state, in the same run
  // folder and with the same results.json as a single point.
  const bool shared_output = shared_scf;
  const auto run_directory = std::filesystem::absolute(pm.prefix());
  const auto scf_directory = shared_output ? run_directory
      : run_directory / "task_0" / "moldft";
  if (shared_output) require_shared_run_layout(world, run_directory);
  if (shared_output && summary)
    *summary = RunSummaryTarget{run_directory,
                                pm.get<IOParameters>().verbosity()};
  if (shared_scf && pm.get<IOParameters>().hdf5())
    throw std::runtime_error("shared SCF checkpoints require native archives");
  if (parser.key_exists("continue")) {
    if (!shared_scf || scf_parameters.restart() != "auto")
      throw std::runtime_error(
          "--continue requires an SCF workflow with restart auto");
    require_scf_restart(world, scf_directory);
  }
  if (shared_scf && scf_parameters.restart() == "read_only") {
    if (user_workflow != "scf" || parser.key_exists("optimize") ||
        scf_parameters.derivatives() || scf_parameters.dipole())
      throw std::runtime_error("read_only supports inspection and plotting, "
                               "not workflow computation");
    inspect_scf(world, scf_directory, scf_parameters);
  } else {

    // A relative `dalton.dir` names a directory beside the deck, but every
    // engine runs from its own diagnostics directory, where the
    // same relative path finds nothing. Resolve it once, against the launch
    // directory, before any stage changes directory.
    auto absolute_dalton_dir = [](auto &params) {
      const auto d = params.template get<std::string>("dalton.dir");
      if (!d.empty() && std::filesystem::path(d).is_relative())
        params.template set_user_defined_value<std::string>(
            "dalton.dir",
            std::filesystem::absolute(d).lexically_normal().string());
    };
    absolute_dalton_dir(pm.get<IOParameters>());
    // `seed_file` likewise names a file beside the deck.
    {
      auto &scf = pm.get<CalculationParameters>();
      const auto f = scf.seed_file();
      if (!f.empty() && std::filesystem::path(f).is_relative())
        scf.set_user_defined_value<std::string>(
            "seed_file", std::filesystem::absolute(f).lexically_normal().string());
    }

    // Deck-level `io` block (roadmap change 5): run-wide restart-backend
    // selection. `io backend hdf5` turns the HDF5 opt-in on for every task
    // that supports it; the response-only `response.hdf5 true` keeps
    // working as an alias (applied here and re-checked in the response
    // adapter). The effective config is stamped into calc_info (when it is
    // written) via Workflow::set_provenance below, and into results.json as
    // provenance.archive_io.
    // HDF5 restart I/O is a molresponse-only path today, so only honor the
    // deck flag (and stamp the provenance below) for the response workflow —
    // a stray `response.hdf5`/`io backend hdf5` in a cc2/cis/oep/moldft deck
    // must NOT flip the global flag or mis-stamp backend=hdf5 (review LOW).
    // `--optimize` turns the workflow's reference into an optimization task
    // (WorkflowBuilders::add_optimize_workflow_drivers).
    const bool optimize_geometry = parser.key_exists("optimize");
    const bool is_response_wf =
        workflow_builders::workflow_kind_from_name(user_workflow) ==
        workflow_builders::WorkflowKind::Response;
    // A response launch can be refused by its response states after the
    // ground state was reused: arm the launch hold, so the reused ground state
    // writes nothing until the response session has planned every state.
    if (is_response_wf && shared_output)
      madness::iteration::launch_hold().armed = true;
    const bool deck_io_hdf5 = pm.get<IOParameters>().hdf5();
    if (deck_io_hdf5 && is_response_wf) {
#ifdef MADNESS_HAS_HDF5
      molresponse_v3::set_hdf5_io_enabled(true);
#else
      throw std::runtime_error(
          "io backend hdf5 (or response.hdf5) requested but this build has "
          "no HDF5 support — configure with -DMADNESS_ENABLE_HDF5=ON");
#endif
    } else if (deck_io_hdf5 && !is_response_wf && world.rank() == 0) {
      print("NOTE: `io backend hdf5` / `response.hdf5` only affects the "
            "response workflow's MRA restart I/O — ignored for --wf=",
            user_workflow);
    }

    // The response workflow is built HERE in the app — MADchem's
    // WorkflowBuilders cannot reference v3 (circular lib dependency), and the
    // v2 engine was removed (M1 decoupling Stage 2). molresponse_v3 is THE
    // response engine; `engine` in old decks is a retired key.
    if (is_response_wf) {
      if (world.rank() == 0)
        print("response engine : molresponse_v3");
      auto reference = make_scf_reference(world, pm);
      // `--optimize --wf=response`: the ground state is the geometry
      // optimization (a restart of the folder's optimization, when it holds
      // one), and the response runs at its final geometry: the live SCF's
      // molecule and its saved state.
      reference->set_geometry_optimization(optimize_geometry);
      wf.addDriver(std::make_unique<qcapp::SinglePointDriver>(reference));
      wf.addDriver(std::make_unique<qcapp::SinglePointDriver>(
          std::make_unique<ResponseApplication<molresponse_v3_lib>>(
              world, pm, reference->calc())));
    } else if (user_workflow == "scf") {
      auto reference = make_scf_reference(world, pm);
      reference->set_geometry_optimization(optimize_geometry);
      wf.addDriver(std::make_unique<qcapp::SinglePointDriver>(reference));
    } else {
      workflow_builders::add_workflow_drivers(world, pm, user_workflow, wf,
                                              optimize_geometry);
    }

// io provenance for ALL tasks (today only response writes MRA restart
// state, but the stamp is run-level: an HDF5 run and a native run must
// be distinguishable from calc_info.json, when written, and results.json).
#ifdef MADNESS_HAS_HDF5
    wf.set_provenance(
        "io",
        {{"backend", molresponse_v3::hdf5_io_enabled() ? "hdf5" : "native"},
         {"hdf5_compiled", true}});
    madness::iteration::archive_io_backend() =
        molresponse_v3::hdf5_io_enabled() ? "hdf5" : "native";
#else
    wf.set_provenance("io", {{"backend", "native"}, {"hdf5_compiled", false}});
#endif

    // Echo the effective input of the whole run before any work starts: the
    // molecule, then each driver's own parameter group. This is the only
    // record of what was actually computed (defaults and derived values
    // included) for a run whose deck sets just a handful of keys.
    if (world.rank() == 0) {
      print_header1("Calculation parameters");
      pm.get<Molecule>().print();
      // The run-wide io block, in the same form as the drivers' blocks.
      static_cast<const QCCalculationParametersBase &>(pm.get<IOParameters>())
          .print(IOParameters::tag, "end");
      wf.print_parameters(world);
      print("");
      print_header1("Starting calculations");
    }

    std::string prefix = pm.prefix();
    wf.run(prefix, shared_output);

    // Human-readable chemistry report: to stdout and <prefix>.out. Both read
    // the workflow's in-memory aggregate (wf.results()), never a file. The
    // machine-readable record is results.json for a workflow of ground state
    // and response, and <prefix>.calc_info.json for the others. A workflow
    // that writes results.json prints its values in summary.txt at the end of
    // the log; only the wall time and citations are added here, printed after
    // that summary.
    if (world.rank() == 0) {
      std::ostringstream text;
      if (shared_output && summary) {
        // The citations come from results.json (the ground state's entry).
        nlohmann::json results = nlohmann::json::object();
        const auto results_path = std::filesystem::path(prefix) / "results.json";
        if (std::filesystem::is_regular_file(results_path)) {
          std::ifstream in(results_path);
          results = nlohmann::json::parse(in, nullptr, false);
          if (results.is_discarded()) results = nlohmann::json::object();
        }
        qcapp::write_wall_time_and_citations(text, wf.results(), results);
        (*summary)->wall_time_and_citations = text.str();
      } else {
        qcapp::write_results_summary(text, wf.results());
        std::cout << text.str();
      }
      // APPEND, never truncate: with the usual `#SBATCH --output=<prefix>.out`
      // this file IS the job's stdout, and opening it for writing wiped the
      // whole run log at the end of every successful run (closeout attempt
      // 12, 2026-09-10: a 97-minute LiH log reduced to the summary).
      std::ofstream report(prefix + ".out", std::ios::app);
      report << text.str();
      print("Wrote results summary :", prefix + ".out");

      // Index any visualization artifacts (cube/dx/line plots) the run
      // produced into <prefix>.viz_manifest.json for gecko/ParaView/VMD.
      qcapp::write_viz_manifest(prefix, wf.results());
    }
  } // solver workflow
}
} // namespace madqc
