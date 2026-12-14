/*
  This file is part of MADNESS.

  Copyright (C) 2007,2010 Oak Ridge National Laboratory

  This program is free software; you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation; either version 2 of the License, or
  (at your option) any later version.

  This program is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
  GNU General Public License for more details.

  You should have received a copy of the GNU General Public License
  along with this program; if not, write to the Free Software
  Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA 02111-1307 USA

  For more information please contact:

  Robert J. Harrison
  Oak Ridge National Laboratory
  One Bethel Valley Road
  P.O. Box 2008, MS-6367

  email: harrisonrj@ornl.gov
  tel:   865-241-3937
  fax:   865-572-0680
*/

#if defined(HAVE_SYS_TYPES_H) && defined(HAVE_SYS_STAT_H) &&                   \
    defined(HAVE_UNISTD_H)

#include <sys/stat.h>
#include <sys/types.h>
#include <unistd.h>

// static inline int file_exists(const char *inpname) {
//     struct stat buffer;
//     int rc = stat(inpname, &buffer);
//     return (rc == 0);
// }

#endif

#include <madness/misc/info.h>
#include <madness/world/worldmem.h>

#include <fstream>
#include <iostream>

#include "WorkflowDriver.hpp"
#include <madness/chem/RootCoordination.h>
#include <madness/chem/SCFRun.h>
#include <madness/chem/StatesOverview.h>
#include <madness_exception.h>

using namespace madness;

/// TODO:
///  - restart options
///  - nemo projections
///  - numerical parameters

void help(const std::string &wf) {
  print("Usage: madqc [options] [input_file]");
  print("  --prefix=<directory>        : workflow output root");
  print("  --continue                  : require an existing shared SCF "
        "checkpoint");
  print("\nOptions:");
  print("  --help=<workflow>           : show this help message");
  print("  --print_parameters=<group>  : print all parameters and exit");
  print("  --restart_info=<directory>  : describe a shared SCF checkpoint and "
        "exit");
  print("  --states=<run folder>       : list the run folder's saved states and "
        "exit");
  print("                                (add --json for JSON; reads, never "
        "changes, the folder)");
  print("  --workflow=<name>           : specify the workflow to run (default: "
        "scf)");
  print("  --optimize                  : optimize the geometry of the "
        "workflow's reference (scf|nemo)");
  print("\nAvailable workflows: " +
        workflow_builders::runnable_workflow_list());
  print("Parameter groups (for --print_parameters): dft, nemo, response, cc2, "
        "cis, oep, pcm, optimization, geometry, io");
  print("\nHow much the run prints: `verbosity` in the io block, one level for "
        "every application:");
  print("  silent     warnings only (summary.txt is still written)");
  print("  progress   one table per update, and the summary at the end of the log");
  print("  breakdown  adds the energy breakdown of each update");
  print("  detail     adds timings and the per-value lines (the default)");
  print("  debug      adds the engines' debug output");
  print("`print_level` is retired in madqc input, in every block.");
  print("");
  if (wf == "scf") {
    print("madqc --wf=scf");
    print("molecular Hartree-Fock and DFT code");
    print("\nexamples: ");
    print("madqc --wf=scf --geometry=h2o.xyz");
    print("madqc --wf=scf --geometry=he --dft=\"k=8\",xc=lda");
    print("madqc --wf=scf --geometry=h2o --dft=\"k=8; "
          "convergence.energy_change=1.e-4; L=30\"");
  } else if (wf == "nemo") {
    print("madqc --wf=nemo");
    print("molecular Hartree-Fock and DFT code with regularized orbitals");
    print("\nexamples: ");
    print("madqc --wf=nemo --geometry=h2o ");
  } else if (wf == "response") {
    print("madqc --wf=response");
    print("Response theory for DFT and Hartree-Fock");
    print("(runs the ground-state SCF first, then linear/quadratic response)");
    print("\nexamples: ");
    print("madqc --wf=response h2o_response.in");
    print("the response block's `protocol` list (optional) lets the response start at a");
    print("finer level than the ground state: a subset of the dft `protocol`, in order,");
    print("ending at the same last level, e.g. dft [1e-4, 1e-6] and response [1e-6]");
    print("see  madqc --print_parameters=response  for all response knobs");
  } else if (wf == "mp2" or wf == "cc2") {
    print("madqc --wf=cc2");
    print("MP2/CC2 code for correlated wave functions");
    print("\nexamples: ");
    print("madqc --wf=cc2 --geometry=h2o --dft=\"k=5; econv=1.e-4; L=30\" "
          "--cc2=\"freeze=1\"");
  } else if (wf == "cis") {
    print("madqc --wf=cis");
    print("CIS code for excited states");
  } else if (wf == "oep") {
    print("madqc --wf=oep");
    print("Optimized effective potential code for DFT");
    print("\nexamples: ");
    print("madqc --wf=oep --geometry=h2o");
  } else if (wf == "optimize") {
    print("madqc --optimize --wf=<scf|nemo>");
    print("Geometry optimization: --wf names the reference method, --optimize "
          "asks for its");
    print("geometry to be optimized. (`--wf=optimize` is not a workflow.)");
    print("\nexamples: ");
    print("madqc --optimize --wf=scf --geometry=h2o");
    print("madqc --optimize --wf=nemo --geometry=lih");
    print(
        "madqc --optimize --wf=scf --geometry=h2o --optimization=\"gtol=1.e-4; "
        "maxiter=10\"");
    print("\nsee  madqc --print_parameters=optimization  for all knobs.");
    print(
        "the in-SCF form (--dft=\"gopt=1\") has been removed; its keyvals are");
    print("retired and error with a pointer to the `optimization` group.");
  }
}

void print_parameters(World &world, const commandlineparser &parser,
                      const std::string &group) {
  Params pm;
  if (group.empty()) {
    print("please specify a data group to print parameters for");
    print("\n  --print_parameters=<group>  : print all parameters and exit");
    print("\nAvailable data groups: dft, nemo, response, cc2, cis, oep, pcm, "
          "optimization, geometry, io");
  } else if (group == "dft" || group == "scf") {
    print("Available parameters for data group: dft");
    auto parameters = pm.get<CalculationParameters>();
    parameters.enable_scf_inputs();
    parameters.print();
  } else if (group == "nemo") {
    print("Available parameters for data group: nemo");
    pm.get<Nemo::NemoCalculationParameters>().print();
  } else if (group == "response") {
    print("Available parameters for data group: response");
    pm.get<ResponseParameters>().print();
  } else if (group == "cc2") {
    print("Available parameters for data group: cc2");
    pm.get<CCParameters>().print();
  } else if (group == "cis") {
    print("Available parameters for data group: cis");
    pm.get<TDHFParameters>().print();
  } else if (group == "oep") {
    print("Available parameters for data group: oep");
    pm.get<OEP_Parameters>().print();
  } else if (group == "optimization") {
    print("Available parameters for data group: optimization");
    pm.get<OptimizationParameters>().print(OptimizationParameters::tag, "end");
  } else if (group == "pcm") {
    print("Available parameters for data group: pcm");
    pm.get<PCMParameters>().print();
  } else if (group == "io") {
    print("Available parameters for data group: io");
    static_cast<const QCCalculationParametersBase &>(pm.get<IOParameters>())
        .print(IOParameters::tag, "end");
  } else if (group == "geometry") {
    Molecule::GeometryParameters geometryparam;
    geometryparam.print("geometry", "end");
  } else {
    std::string msg = "Unknown data group: " + group +
                      "\nAvailable data group are: dft, nemo, response, cc2, "
                      "cis, oep, pcm, optimization, geometry, io\n";
    print(msg);
  }
}

// `--states`: the overview of saved states solves nothing, so the runtime
// starts quietly (its --json output is JSON alone) with two threads.
static bool overview_requested(int argc, char **argv) {
  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    if (arg == "--states" || arg.rfind("--states=", 0) == 0)
      return true;
  }
  return false;
}

int main(int argc, char **argv) {
  World &world = overview_requested(argc, argv) ? initialize(argc, argv, 2, true)
                                                : initialize(argc, argv);
  int rc = 0;
  bool solver_started = false;
  std::optional<madqc::RunSummaryTarget> summary;
  try {
    commandlineparser parser(argc, argv);
    // The overview of saved states prints only itself, so --json is JSON alone.
    const bool overview = parser.key_exists("states");
    if (world.rank() == 0 && !overview)
      print_header1("MADQC -- Multiresolution Quantum Chemistry Code");
    if (overview) {
      // --states=<run folder>, or --states <run folder> (then read as the
      // positional input), or the current folder.
      std::string path = parser.value_raw("states");
      if ((path.empty() || path == "states") &&
          parser.key_exists("user_defined_input_file"))
        path = parser.value_raw("input");
      if (path.empty() || path == "states")
        path = ".";
      if (world.rank() == 0) {
        const std::filesystem::path run(path);
        if (!std::filesystem::is_directory(run))
          throw std::runtime_error("--states: not a folder: " + path);
        const auto entries = iteration::list_saved_states(run);
        if (parser.key_exists("json"))
          std::cout << iteration::states_overview(run, entries).dump(2) << std::endl;
        else
          std::cout << iteration::states_table(run, entries) << std::flush;
      }
    } else if (parser.key_exists("help")) {
      help(parser.value("help"));
    } else if (parser.key_exists("print_parameters")) {
      print_parameters(world, parser, parser.value("print_parameters"));
    } else if (parser.key_exists("restart_info")) {
      std::string path = parser.value_raw("restart_info");
      if (path.empty() || path == "restart_info")
        path = ".";
      CalculationParameters inspection;
      inspect_scf(world, std::filesystem::absolute(path), inspection);
    } else {
      startup(world, argc, argv, true);
      solver_started = true;
      if (world.rank() == 0) {
        print(info::print_revision_information());
        print("    git source commit ...     ", info::git_commit());
      }
      madqc::run_workflow(world, parser, &summary);
    }
  } catch (const madness::saved_state::records::Refused &e) {
    // A refused launch wrote nothing into the run folder: its results.json is
    // an earlier launch's, so its summary is not printed as this one's.
    rc = 1;
    summary.reset();
    if (world.rank() == 0)
      print(e.what());
  } catch (const MadnessException &e) {
    rc = 1;
    if (world.rank() == 0)
      print(e.what(), e.filename, e.msg, e.line);
  } catch (const std::exception &e) {
    rc = 1;
    if (world.rank() == 0)
      print(e.what());
  }
  world.gop.fence();
  // states.json, from the archives, once the launch's work is recorded. Not
  // for a refused launch (summary was reset), and held with the other
  // run-folder writes while the launch is not yet accepted.
  if (summary)
    madqc::write_states_overview(world, summary->directory);
  if (solver_started)
    print_stats(world);
  // Last in the log: the text of summary.txt, from results.json.
  madqc::print_run_summary(world, summary);
  finalize();
  return rc;
}
