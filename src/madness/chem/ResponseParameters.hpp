#pragma once
#include <madness/chem/ConvergenceSettings.h>
#include <madness/mra/QCCalculationParametersBase.h>

using namespace madness;

struct ResponseParameters : public QCCalculationParametersBase {
    static constexpr char const* tag = "response";
    /// The convergence keys a response solver may override (step 6.4). The
    /// frequency response cannot judge an energy change.
    static std::vector<std::string> override_keys(const std::string& solver) {
        std::vector<std::string> keys;
        for (const auto* name : {"bsh_residual", "density_change", "energy_change", "kinetic_change", "floor_factor"})
            if (solver != "freq" || std::string(name) != "energy_change")
                keys.push_back(solver + ".convergence." + name);
        return keys;
    }
    /// Every convergence target or floor, shared or per solver.
    static bool convergence_key(const std::string& key) {
        for (const auto* prefix : {"convergence.", "freq.convergence.", "excited.convergence."})
            if (key.starts_with(prefix)) {
                const auto name = key.substr(std::string(prefix).size());
                return name == "bsh_residual" || name == "density_change" || name == "energy_change" ||
                       name == "kinetic_change" || name == "floor_factor";
            }
        return false;
    }
    /// An unwritten target is the solver's default (shared keys) or the shared
    /// value (overrides): the listing says "unset".
    [[nodiscard]] std::string listed_value(const std::string& key) const override {
        return convergence_key(key) ? "unset" : std::string();
    }
    [[nodiscard]] std::set<std::string> full_precision_keys() const override {
        return {"freq.convergence.bsh_residual", "freq.convergence.density_change",
                "freq.convergence.kinetic_change", "freq.convergence.floor_factor",
                "excited.convergence.bsh_residual", "excited.convergence.density_change",
                "excited.convergence.energy_change", "excited.convergence.kinetic_change",
                "excited.convergence.floor_factor",
                "accuracy.bsh_residual", "accuracy.kinetic_trace_change",
                "progress.minimum_relative_improvement",
                "convergence.bsh_residual", "convergence.bsh_residual.relative",
                "convergence.density_change", "convergence.density_change.relative",
                "convergence.energy_change", "convergence.energy_change.relative",
                "convergence.kinetic_change", "convergence.kinetic_change.relative", "convergence.floor_factor"};
    }
    static bool retired_input(const std::string& key) {
        return key.starts_with("accuracy.") || key.starts_with("progress.") || key.starts_with("stall.") ||
            key == "convergence.use_default_criteria" ||
            key == "dconv" || key == "excited.guess_max_iter" || key == "seed.es_warmup";
    }
    /// Keys retired because nothing reads them or what they set has no effect
    /// (step 6.2 inventory). They stay registered so a deck that writes one gets
    /// this message; empty for any other key.
    static std::string removed_input(const std::string& key) {
        const auto retired = [&](const std::string& why) { return "`" + key + "` has been retired: " + why; };
        if (key == "prefix") return retired("the run's files are named by the dft block's `prefix`");
        if (key == "fock_json_file" || key == "archive")
            return retired("the response reads the ground state from the run folder");
        if (key == "nwchem" || key == "nwchem_dir")
            return retired("it had no effect; an NWChem seed is `seed nwchem` with `nwfile` in the dft block");
        if (key == "maxsub")
            return retired("it had no effect; the KAIN subspace is `freq.maxsub` for the frequency response "
                           "and `excited.maxsub` for excited states");
        if (key == "xc" || key == "hfexalg" || key == "deriv" || key == "dft_deriv" || key == "localize")
            return retired("the response uses the ground state's value; set `" + key + "` in the dft block");
        if (key == "engine") return retired("molresponse_v3 is the only response engine; delete the line");
        if (key == "excited.enable")
            return retired("`excited.num_states N` with N > 0 computes N excited states; 0 (the default) none");
        if (key == "seed.freq_tol" || key == "seed.es_y")
            return retired("it is Dalton-only and is now `dalton." + key.substr(5) + "`");
        if (key == "dalton.dir") return retired("set `dalton.dir` in the io block (it already won over this alias)");
        if (key == "beta.or")
            return retired("optical rectification is not implemented (its quadratic source needs "
                           "signed-frequency legs); drop it for SHG or static beta");
        if (key == "hdf5")
            return retired("the response's restart files are native archives; HDF5 restart is not supported, "
                           "and every run that set it was refused");
        // Step 6.4: each response solver has its own iteration settings.
        for (const auto& [old_key, leaf] : std::initializer_list<std::pair<const char*, const char*>>{
                 {"maxiter", "maxiter"}, {"kain", "kain"}, {"kain.min_residual", "kain_start_residual"},
                 {"maxrotn", "maxrotn"}})
            if (key == old_key)
                return retired(std::string("each response solver has its own: `freq.") + leaf +
                               "` for the frequency response, `excited." + leaf + "` for excited states");
        for (const auto* none : {"step_restrict", "beta.shg", "beta.all_triplets", "state_parallel",
                                 "state_parallel_groups", "state_parallel_min_states",
                                 "state_parallel_property_group", "state_parallel_point_start_protocol",
                                 "force_retry_removed_frequencies", "excited.owner_group"})
            if (key == none) return retired("it had no effect");
        return {};
    }
    bool visible_input(const std::string& key) const override {
        return key != "print_level" && key != "freq.convergence.energy_change" && removed_input(key).empty() && !retired_input(key) && !iteration::retired_convergence_input(key);
    }
    void validate_input_value(const std::string& key, const std::string& value) const override {
        if (auto removed = removed_input(key); !removed.empty()) throw std::invalid_argument(removed);
        if (retired_input(key)) throw std::invalid_argument("unknown input: " + key);
        if (key == "freq.convergence.energy_change")
            throw std::invalid_argument("freq.convergence.energy_change: the frequency response cannot judge an "
                                        "energy change (its frequency is fixed); excited.convergence.energy_change "
                                        "or the shared convergence.energy_change set the excited states' target");
        if ((key == "freq.maxsub" || key == "excited.maxsub") && std::stol(value) < 1)
            throw std::invalid_argument(key + " must be at least 1");
        if ((key == "freq.maxiter" || key == "excited.maxiter") && std::stol(value) < 1)
            throw std::invalid_argument(key + " must be at least 1");
        if (const auto retired = iteration::retired_convergence_input(key)) throw std::invalid_argument(*retired);
        if (key == "checkpoint.every_iterations" || key == "freq.maxiter" || key == "excited.maxiter" ||
            key == "freq.maxrotn" || key == "excited.maxrotn" || key == "freq.kain_start_residual" ||
            key == "excited.kain_start_residual" || key == "convergence.floor_factor" ||
            ((key.starts_with("freq.convergence.") || key.starts_with("excited.convergence.")) && convergence_key(key)) ||
            key.starts_with("convergence.bsh_residual") || key.starts_with("convergence.density_change") ||
            key.starts_with("convergence.energy_change") || key.starts_with("convergence.kinetic_change")) {
            std::size_t used=0;
            const double number=std::stod(value,&used);
            if (!std::isfinite(number) || number<0.0 || value.find_first_not_of(" \t",used)!=std::string::npos)
                throw std::invalid_argument("invalid nonnegative input: "+key);
        }
    }
    ResponseParameters(const ResponseParameters& other) = default;
    ResponseParameters(World& world, const commandlineparser& parser) : ResponseParameters() {
        read_input_and_commandline_options(world, parser, tag);
        set_derived_properties();
        validate_user_specified_properties();
    }
    ResponseParameters() {
        ignore_unknown_keys = false;
        // Retired keys stay registered so a deck that writes them gets a migration error.
        initialize<std::vector<std::string>>("convergence.criteria", {}, "retired: targets select the criteria");
        for (const auto* metric : {"bsh_residual", "density_change", "energy_change", "kinetic_change"}) {
            initialize<double>(std::string("convergence.")+metric,
                std::string(metric)=="kinetic_change" ? -1.0 : 5e-4,
                std::string(metric)=="kinetic_change"
                    ? "Convergence target for both solvers; unset: not a criterion, writing it makes it one"
                    : std::string(metric)=="energy_change"
                    ? "Convergence target; only the excited states judge it (the frequency is fixed input). "
                      "Unset: 5e-4"
                    : "Convergence target for both solvers; unset: 5e-4");
            initialize<double>(std::string("convergence.")+metric+".relative", 0.0, "retired: the limit rule belongs to the application");
        }
        initialize<double>("convergence.floor_factor", -1.0,
                           "floor = factor * protocol threshold, for both solvers; unset: 5");
        // Per-solver overrides (step 6.4): each replaces the shared value for
        // that metric and that solver only.
        for (const auto* solver : {"freq", "excited"})
            for (const auto& key : override_keys(solver)) {
                const auto shared = key.substr(key.find(".convergence.") + 1);
                initialize<double>(key, -1.0,
                                   std::string(std::string(solver) == "freq" ? "frequency response" : "excited states") +
                                       " only: replaces `" + shared + "`; unset: the shared value");
            }
        // Registered so a deck that writes it gets the reason, not "unknown key".
        initialize<double>("freq.convergence.energy_change", -1.0,
                           "not an input: the frequency response cannot judge an energy change");
        initialize<int>("checkpoint.every_iterations", 0, "Shared checkpoint interval; zero saves endpoints only");
        initialize<std::string>("prefix", "response", "prefixes your output/restart/json/plot/etc files");
        initialize<std::string>("fock_json_file", "moldft.fock.json", "data file for fock matrix");
        initialize<std::string>("archive", "../moldft.restartdata", "file to read ground parameters from");
        initialize<bool>("nwchem", false, "Using nwchem files for intelligent starting guess");
        initialize<std::string>("nwchem_dir", "none", "Root name of nwchem files for intelligent starting guess");
        // Retired: madqc rejects it in any block (madqc_retired_key); the run's
        // level is the io block's `verbosity`, which the response reads directly.
        initialize<int>("print_level", 3, "retired: use `verbosity` in the io block");
        // Retired in step 6.4 (removed_input): each solver has its own.
        initialize<bool>("kain", true, "retired: use `freq.kain` or `excited.kain`");
        initialize<double>("kain.min_residual", 0.1,
                           "retired: use `freq.kain_start_residual` or `excited.kain_start_residual`");
        initialize<bool>("diagnostics.properties", false,
                         "Add cheap property values (polarizability rows of dipole states, excitation "
                         "energies) to each per-update history row, marked as diagnostics. Never a result, "
                         "and never starts a second-order (beta, Raman, 2PA) step.");
        // Written targets of a named stage (DESIGN B8): dconv is the
        // induced-density-change target; a driven response has no energy one.
        for (const auto* metric : {"bsh_residual", "kinetic_trace_change"})
            initialize<double>(std::string("accuracy.") + metric, -1.0,
                               "Explicit named response accuracy target; "
                               "omitted means inactive.");
        initialize<bool>(
            madness::convergence::use_default_criteria_key, true,
            "Named stages: true, the engine check decides convergence; false, "
            "the written targets decide (DESIGN B8)");
        initialize<int>("progress.window", 0,
                        "Explicit named FD progress lookback; 0 disables.");
        initialize<double>("progress.minimum_relative_improvement", -1.0,
                           "Explicit experimental improvement fraction strictly between zero and one; requires accuracy targets.");
        initialize<int>(
            "stall.window", 0,
            "Excited-state plateau detector: stop the bundle's solve when its "
            "density change and |dw| have not improved by stall.ratio over "
            "this many iterations while still above the targets. 0 (the "
            "default) leaves it off: the solve runs to maxiter. The driven "
            "legs have no plateau detector.");
        initialize<double>(
            "stall.ratio", 0.1,
            "Excited-state plateau detector: minimum relative improvement of "
            "the gate distance over stall.window iterations to count as "
            "progress.");
        initialize<std::vector<double>>("protocol", {},
                                        "the response's own protocol levels; omitted: the dft block's list. "
                                        "Each level must be a level of the dft list, in its order, and the last "
                                        "must be the dft list's last");
        initialize<double>("maxrotn", .50, "retired: use `freq.maxrotn` or `excited.maxrotn`");
        initialize<size_t>("maxsub", 8, "retired: use `freq.maxsub` or `excited.maxsub`");
        // How each response solver iterates (step 6.4). The frequency response
        // also solves the derived legs of beta, Raman and two-photon absorption.
        initialize<size_t>("freq.maxiter", 25,
                           "frequency response: the most iterations at each protocol level");
        initialize<bool>("freq.kain", true, "frequency response: KAIN on or off");
        initialize<size_t>("freq.maxsub", 5,
                           "frequency response: the largest number of previous iterates the KAIN solver keeps");
        initialize<double>("freq.maxrotn", 0.5,
                           "frequency response: step restriction; a step longer than this times "
                           "max(1, |x|) is scaled back. 0 disables");
        initialize<double>("freq.kain_start_residual", 0.1,
                           "frequency response: KAIN is used in an iteration only once the BSH "
                           "residual is below this (plain BSH steps above it). 0: from the first iteration");
        initialize<size_t>("excited.maxiter", 25,
                           "excited states: the most iterations at each protocol level");
        initialize<bool>("excited.kain", true,
                         "excited states: KAIN on or off in the main solve (the warm-up never uses it)");
        initialize<size_t>("excited.maxsub", 8,
                           "excited states: the largest number of previous iterates the KAIN solver keeps");
        initialize<double>("excited.maxrotn", 0.5,
                           "excited states: step restriction; a step longer than this times "
                           "max(1, |x|) is scaled back. 0 disables");
        initialize<double>("excited.kain_start_residual", 0.1,
                           "excited states: KAIN is used only once the BSH residual is below this. "
                           "Unwritten, it applies to a solve that starts from a seed or saved roots; "
                           "a solve that starts from its own warm-up uses KAIN from the start (D-122)");
        initialize<std::string>("xc", "hf", "XC input line");
        initialize<std::string>("hfexalg", "multiworld_row",
                                "hf exchange algorithm: choose from multiworld "
                                "(default), multiworld_row, smallmem, largemem");
        initialize<double>("dconv", 1e-6, "density convergence");
        initialize<bool>("step_restrict", true, "Toggles step restriction");
        initialize<std::vector<std::string>>("requested_properties", {"polarizability"},
                                             "properties to calculate: polarizability, "
                                             "hyperpolarizability, raman");
        initialize<std::string>("engine", "v3",
                                "response engine backend: v3 (molresponse_v3 — alpha, beta, "
                                "single-component raman; ES experimental). 'v2' was removed "
                                "(M1) and is rejected with a migration hint.",
                                {"v2", "v3"}); // retired: removed_input
        initialize<bool>("hdf5", false, "retired: HDF5 restart is not supported by the response");
        initialize<int>("subworlds", 0,
                        "fan independent frequency-response states across this many "
                        "node-aligned subworlds (F2 state-parallel path; the excited "
                        "states always run on one World); 0 = "
                        "single-World reference path. Use <= nodes, and note "
                        "PMIx on some clusters caps tasks/node at 2.");
        initialize<int>("subworld_ranks", 0,
                        "ranks per state-parallel subworld for the frequency-response "
                        "states (large-system regime). "
                        "> 0 switches the fan-out to a universe-level contiguous "
                        "split: G = min(items, universe_ranks / subworld_ranks) "
                        "subworlds that may span nodes (e.g. 64 = 8 nodes x 8 ranks "
                        "per state, the SCF sizing for ~300 MOs). 0 = per-node "
                        "packing controlled by `subworlds`.");
        initialize<bool>("beta.shg", true,
                         "compute only SHG beta triplets (omegaB=omegaC, "
                         "omegaA=-(omegaB+omegaC))");
        initialize<bool>("beta.or", false, "retired: optical rectification is not implemented");
        initialize<bool>("beta.all_triplets", false, "compute full beta triplet grid over all (omegaB, omegaC) pairs");
        initialize<std::vector<double>>("beta.frequencies", {},
                                        "driver frequencies for the hyperpolarizability (SHG: legs at w and 2w). "
                                        "Empty (default) = every dipole.frequencies entry, which for a grid "
                                        "reaching 0.2 au also solves 2w = 0.4 au legs above the first pole "
                                        "(closeout attempt 12: near-resonant legs that never converge).");
        initialize<std::string>("state_parallel", "off", "state-level subgroup scheduling mode (off, auto, on)", {"off", "auto", "on"});
        initialize<size_t>("state_parallel_groups", 1, "number of processor groups for state-level subgroup scheduling");
        initialize<size_t>("state_parallel_min_states", 4,
                           "minimum number of generated states before auto state-parallel mode "
                           "activates");
        initialize<size_t>("state_parallel_property_group", 0, "subgroup id used for property assembly in state-parallel mode");
        initialize<size_t>("state_parallel_point_start_protocol", 1,
                           "first protocol index where state-parallel mode may fan out by "
                           "state-frequency point ownership");
        initialize<bool>("force_retry_removed_frequencies", false,
                         "allow retry of frequencies previously marked "
                         "remove_from_frequency_set");
        initialize<bool>("excited.enable", false, "retired: `excited.num_states` > 0 turns excited states on");
        initialize<size_t>("excited.num_states", 0, "number of excited states (roots) to compute; 0: none");
        initialize<bool>("excited.tda", false, "use Tamm-Dancoff approximation in excited-state stage");
        initialize<bool>("excited.tpa", false,
                         "two-photon absorption: with excited.num_states > 0, also "
                         "solve the derived dipole legs at half of each "
                         "converged root energy (3 per root) and run the 2PA "
                         "residue contraction. Off = roots only. The legs are "
                         "frequency-response states: they iterate with the freq.* "
                         "settings, and a Dalton seed reaches them through dalton.freq_tol.");
        initialize<size_t>("excited.guess_max_iter", 5, "maximum iterations for excited-state guess stage");
        initialize<size_t>("excited.owner_group", 0, "subgroup lane reserved for excited-state bundle execution");
        initialize<std::string>("excited.guess", "solid_harmonics",
                                "excited-state initial-guess generator. solid_harmonics "
                                "(default): angular trials (solid harmonic x occupied "
                                "orbital) — structurally blind to totally-symmetric / "
                                "radially-excited states on atoms. virtual_ao: "
                                "energy-ordered single excitations into AO-basis virtual "
                                "orbitals (NWChem CIS-diagonal guess; closed-shell only). "
                                "random: envelope-localized noise (cold but unbiased).",
                                {"solid_harmonics", "virtual_ao", "random"});
        initialize<std::string>("excited.guess_basis", "aug-cc-pvdz",
                                "Gaussian AO basis projected to build the virtual_ao "
                                "excited-state guess (ignored by other guess modes). "
                                "Radial rank per l-sector = #shells(l) - #occupied(l), "
                                "so a larger basis reaches further up the radial ladder.");
        //** if properites are requested, then one should specify directions,
        // frequencies, and atom_indices(for nuclear response) */
        initialize<bool>("property", false, "Compute properties");
        initialize<bool>("dipole", false, "Compute linear dipole response");
        initialize<std::vector<double>>("dipole.frequencies", {0.0}, "frequencies for dipole response");
        initialize<std::string>("dipole.directions", "xyz", "directions for dipole response");
        initialize<bool>("nuclear", false, "Compute nuclear response");
        initialize<std::string>("nuclear.directions", "xyz", "directions for nuclear response");
        initialize<std::vector<double>>("nuclear.frequencies", {0.0}, "frequencies for nuclear response");
        initialize<int>(
            "raman.nuc_atom", 0,
            "vibrational Raman: index of the displaced atom (0-based) for a "
            "single polarizability-gradient component, or -1 for the full set: "
            "all 3N nuclear coordinates, the Hessian from the same nuclear "
            "response states, and the normal-mode Raman spectrum "
            "(properties.vibrational_analysis / raman_spectra). The unnamed "
            "path's spelling of one coordinate; raman.atoms and "
            "raman.directions (lists) are the other, and writing both is an "
            "error.");
        initialize<int>("raman.nuc_axis", 2,
                        "vibrational Raman: Cartesian axis of the displacement, 0=x 1=y 2=z.");
        initialize<std::vector<int>>(
            "raman.atoms", {},
            "vibrational Raman: the displaced atoms (0-based) of the "
            "polarizability gradient, as a list; empty = every atom. With "
            "raman.directions it spans the nuclear coordinates (atoms x "
            "directions): derivative rows for exactly those, no normal-mode "
            "analysis. Both empty: raman.nuc_atom decides (D-020).");
        initialize<std::string>(
            "raman.directions", "",
            "vibrational Raman: the displacement axes of the polarizability "
            "gradient, out of xyz; empty = x, y and z. See raman.atoms.");
        initialize<std::vector<double>>(
            "raman.frequencies", {},
            "optical frequencies of the polarizability gradient (the dipole "
            "legs at w, the nuclear legs at 0). Empty (default) = every "
            "dipole.frequencies entry, like beta.frequencies.");
        initialize<bool>("quadratic", false, "Compute quadratic response properties from defined perturbations");
        initialize<std::string>("seed", "none",
                                "seed functions for response states that have no saved state, named by "
                                "their source. A seed in seeds/response/ is used only when this key names "
                                "the source its lineage records; any other is ignored with one line. "
                                "dalton: the Dalton seeds (written by madqc from the io block's "
                                "`dalton.dir`, or by the seed_from_dalton tool); madqc "
                                "imports the missing ones from `dalton.dir`, which is required. "
                                "pymra_hdf5: the seeds written by the seed_es_from_hdf5 tool. "
                                "`dalton.dir` without a `seed dalton` is an input error.",
                                {"none", "dalton", "pymra_hdf5"});
        initialize<std::string>("dalton.dir", "", "retired: set `dalton.dir` in the io block");
        initialize<std::string>("seed.es_y", "zero", "retired: use `dalton.es_y`", {"dalton", "zero"});
        initialize<double>("seed.freq_tol", 0.0, "retired: use `dalton.freq_tol`");
        initialize<std::string>("dalton.es_y", "zero",
                                "excited-state seed from `seed dalton`: y block = 'dalton' (DALTON de-excitation "
                                "vector, -sqrt2 Y) or 'zero' (X only; the Full solver builds y as after a TDA "
                                "warmup). 2026-09-10: the DALTON y block made the seeded RPA solve diverge "
                                "(h2o, lih) while X-only seeds behave like a converged TDA warmup; default zero "
                                "until the y convention is validated.", {"dalton", "zero"});
        initialize<bool>("seed.es_warmup", false,
                         "excited-state seed from `seed dalton`: false = start the Full (RPA) solve "
                         "directly from the seed at the active protocol level (no TDA warmup); true = run the "
                         "KAIN-free TDA warmup from the seed's X block first, then promote to Full. "
                         "Diagnostic knob (2026-09-10); the seeded workflow wants false.");
        initialize<double>("dalton.freq_tol", 0.0,
                           "nearest-frequency DALTON seed for FD legs whose frequency is NOT "
                           "in the RSPVEC (the derived two-photon legs at omega_f/2: MADNESS's "
                           "omega_f differs from DALTON's by ~1e-3 au). 0 (default) = exact "
                           "match only (the `seed dalton` behaviour); > 0 = use the closest DALTON N(omega) "
                           "record within this tolerance (au) as the starting functions. Ignored without `seed dalton`.");
        initialize<std::string>("localize", "canon", "localization method", {"pm", "boys", "new", "canon"});
        initialize<size_t>("maxiter", 25, "retired: use `freq.maxiter` or `excited.maxiter`");
        initialize<std::string>("deriv", "abgv", "derivative method", {"abgv", "bspline", "ble"});
        initialize<std::string>("dft_deriv", "bspline", "derivative method for gga potentials", {"abgv", "bspline", "ble"});
    }

    std::string get_tag() const override {
        return std::string(tag);
    }

    // D-128: a directory is a path: its case is kept (the deck reader and the
    // stored text lowercase every other value).
    std::set<std::string> case_sensitive_keys() const override {
        return {"dalton.dir"};
    }

public:
    using QCCalculationParametersBase::read_input_and_commandline_options;


    [[nodiscard]] int subworlds() const {
        return get<int>("subworlds");
    }
    [[nodiscard]] int subworld_ranks() const {
        return get<int>("subworld_ranks");
    }
    /// One response solver's iteration settings (step 6.4): `solver` is
    /// "freq" (the frequency response) or "excited".
    [[nodiscard]] size_t solver_maxiter(const std::string& solver) const {
        return get<size_t>(solver + ".maxiter");
    }
    [[nodiscard]] bool solver_kain(const std::string& solver) const {
        return get<bool>(solver + ".kain");
    }
    [[nodiscard]] double solver_maxrotn(const std::string& solver) const {
        return get<double>(solver + ".maxrotn");
    }
    [[nodiscard]] double solver_kain_start_residual(const std::string& solver) const {
        return get<double>(solver + ".kain_start_residual");
    }
    [[nodiscard]] double dconv() const {
        return get<double>("dconv");
    }
    [[nodiscard]] bool quadratic() const {
        return get<bool>("quadratic");
    }
    /// the response block's `seed`: "none" or "dalton"
    [[nodiscard]] std::string seed() const {
        return get<std::string>("seed");
    }
    [[nodiscard]] bool seed_es_warmup() const {
        return get<bool>("seed.es_warmup");
    }
    [[nodiscard]] std::string seed_es_y() const {
        return get<std::string>("dalton.es_y");
    }
    [[nodiscard]] double seed_freq_tol() const {
        return get<double>("dalton.freq_tol");
    }
    [[nodiscard]] int stall_window() const {
        return get<int>("stall.window");
    }
    [[nodiscard]] double stall_ratio() const {
        return get<double>("stall.ratio");
    }
    [[nodiscard]] bool property() const {
        return get<bool>("property");
    }
    [[nodiscard]] std::vector<std::string> requested_properties() const {
        return get<std::vector<std::string>>("requested_properties");
    }
    [[nodiscard]] std::vector<double> beta_frequencies() const {
        return get<std::vector<double>>("beta.frequencies");
    }
    [[nodiscard]] bool dipole() const {
        return get<bool>("dipole");
    }
    /// Excited states are computed when the deck asks for at least one root.
    [[nodiscard]] bool excited_enable() const {
        return excited_num_states() > 0;
    }
    [[nodiscard]] bool excited_tpa() const {
        return get<bool>("excited.tpa");
    }
    [[nodiscard]] size_t excited_num_states() const {
        return get<size_t>("excited.num_states");
    }
    [[nodiscard]] bool excited_tda() const {
        return get<bool>("excited.tda");
    }
    [[nodiscard]] size_t excited_guess_max_iter() const {
        return get<size_t>("excited.guess_max_iter");
    }
    /// The response's own protocol list as written; empty when the deck does
    /// not write one (the response then climbs the dft block's list).
    [[nodiscard]] std::vector<double> protocol() const {
        return get<std::vector<double>>("protocol");
    }
    [[nodiscard]] size_t freq_maxsub() const {
        return get<size_t>("freq.maxsub");
    }
    [[nodiscard]] size_t excited_maxsub() const {
        return get<size_t>("excited.maxsub");
    }
    [[nodiscard]] std::string excited_guess() const {
        return get<std::string>("excited.guess");
    }
    [[nodiscard]] std::string excited_guess_basis() const {
        return get<std::string>("excited.guess_basis");
    }
    [[nodiscard]] std::vector<double> dipole_frequencies() const {
        return get<std::vector<double>>("dipole.frequencies");
    }
    [[nodiscard]] bool diagnostic_properties() const { return get<bool>("diagnostics.properties"); }
    [[nodiscard]] std::string dipole_directions() const {
        return get<std::string>("dipole.directions");
    }
    [[nodiscard]] bool nuclear() const {
        return get<bool>("nuclear");
    }
    [[nodiscard]] std::vector<double> nuclear_frequencies() const {
        return get<std::vector<double>>("nuclear.frequencies");
    }
    [[nodiscard]] std::string nuclear_directions() const {
        return get<std::string>("nuclear.directions");
    }
    [[nodiscard]] int raman_nuc_atom() const { return get<int>("raman.nuc_atom"); }
    [[nodiscard]] int raman_nuc_axis() const { return get<int>("raman.nuc_axis"); }
    [[nodiscard]] std::vector<int> raman_atoms() const {
        return get<std::vector<int>>("raman.atoms");
    }
    [[nodiscard]] std::string raman_directions() const {
        return get<std::string>("raman.directions");
    }
    [[nodiscard]] std::vector<double> raman_frequencies() const {
        return get<std::vector<double>>("raman.frequencies");
    }

private:
    void validate_user_specified_properties() {
        // only validate if the user explicitly set requested_properties
        if (property()) {
            auto props = requested_properties();
            for (auto const& prop : props) {
                if (prop == "polarizability" || prop == "hyperpolarizability") {
                    if (!is_user_defined("dipole.frequencies") || !is_user_defined("dipole.directions"))
                        throw std::runtime_error("When requesting '" + prop +
                                                 "', you must also set dipole.frequencies "
                                                 "and dipole.directions.");
                }
                if (prop == "raman") {
                    if (!is_user_defined("dipole.frequencies") || !is_user_defined("dipole.directions") || !is_user_defined("nuclear.frequencies") || !is_user_defined("nuclear.directions"))
                        throw std::runtime_error("When requesting 'raman', you must set both dipole.* and "
                                                 "nuclear.* parameters.");
                }
            }
        }
    }

    void set_derived_properties() {
        // only override if user did NOT explicitly set requested_properties

        std::vector<std::string> props;
        if (!property()) {
            bool dip = dipole();
            bool nuc = nuclear();
            bool quad = quadratic();

            if (quad) {
                // quadratic response
                if (dip and nuc) {
                    // both nuclear & dipole kicks → Raman
                    props = {"polarizability", "hyperpolarizability", "raman"};
                } else {
                    // any pure quadratic dipole perturbations → α & β
                    props = {"polarizability", "hyperpolarizability"};
                }
            } else {
                // linear response only
                if (dip) {
                    props.push_back("polarizability");
                }
                // you could add a nuclear‐only property here if desired:
                // if (nuc) props.push_back("nuclear_response");
            }
        }
        if (!props.empty()) {
            // set_derived_value will only apply if precedence < derived
            set_derived_value("requested_properties", props);
        }
    }
};
