#include <madness/chem/SCFRun.h>
#include <madness/chem/SCFCheckpoint.h>
#include <madness/chem/RunFiles.h>
#include <madness/chem/IterationOutput.h>
#include <madness/chem/SCFScientificSettings.h>
#include <madness/chem/TimingRecords.h>
#include <madness/chem/IterationHistory.h>
#include <madness/misc/info.h>
#include <unistd.h>
#include <chrono>
#include <ctime>
#include <exception>
#include <algorithm>
#include <set>
#include <type_traits>

namespace madness {
namespace {
namespace cp = saved_state;
namespace it = iteration;
using json = cp::json;

void prepare(World& world, SCF& scf, it::Protocol protocol) {
    scf.set_protocol<3>(world, protocol.thresh);
    cp::records::require(FunctionDefaults<3>::get_k() == protocol.k, "inconsistent SCF protocol order");
    scf.make_nuclear_potential(world);
    scf.pcm_param.set_derived_values(scf.param);
    if (scf.param.pcm_data() != "none") scf.pcm = PCM(world, scf.molecule, scf.pcm_param, false);
}

std::vector<it::Protocol> protocols(const SCF& scf) {
    std::vector<it::Protocol> result;
    for (const double t : scf.param.protocol()) {
        const int k = scf.param.k() == -1 ? (t >= 0.9e-2 ? 4 : t >= 0.9e-4 ? 6 :
            t >= 0.9e-6 ? 8 : t >= 0.9e-8 ? 10 : 12) : scf.param.k();
        result.push_back({t, k});
    }
    cp::records::require(!result.empty(), "SCF protocol cannot be empty");
    return result;
}

void resize_bundle(World& world, SCF& scf, int alpha, int beta) {
    scf.param.set_user_defined_value("nmo_alpha", alpha);
    if (scf.param.have_beta()) scf.param.set_user_defined_value("nmo_beta", beta);
    const auto resize = [&](vecfuncT& functions, tensorT& eps, tensorT& occ, std::vector<int>& sets, int n) {
        if (static_cast<int>(functions.size()) > n) {
            functions.resize(n); sets.resize(n);
            eps = copy(eps(Slice(0, n - 1))); occ = copy(occ(Slice(0, n - 1)));
        }
    };
    resize(scf.amo, scf.aeps, scf.aocc, scf.aset, alpha);
    if (scf.param.have_beta()) resize(scf.bmo, scf.beps, scf.bocc, scf.bset, beta);
    scf.pad_virtuals_from_guess(world);
}

// One node's measured values, keyed in results.json by its folder name, with
// the number of updates it took at its saved level and its status (none for a
// node this request cannot judge).
json state_metrics(const it::NodeDescription& saved, const char* status) {
    json subjects = json::object();
    for (const auto& state : it::stored_metrics(saved, {"scf", saved.protocol, 0, "saved"}).states) {
        json values = json::object(), unavailable = json::object();
        for (const auto& [metric, value] : state.metrics) {
            if (value.status == it::Availability::measured) values[it::metric_name(metric)] = *value.value;
            else unavailable[it::metric_name(metric)] = {{"status", value.status == it::Availability::not_applicable ?
                "not_applicable" : "unavailable"}, {"reason", value.reason}};
        }
        subjects[state.id] = {{"values", values}, {"availability", unavailable}};
    }
    json metrics{{"protocol", cp::records::protocol_record(saved.protocol)}, {"updates", saved.updates_at_protocol},
                 {"subjects", subjects}};
    if (status != nullptr) metrics["status"] = status;
    return metrics;
}

// A tensor's elements in row-major order.
json tensor_values(const Tensor<double>& t) {
    const Tensor<double> flat = copy(t);
    json values = json::array();
    for (long i = 0; i < flat.size(); ++i) values.push_back(flat.ptr()[i]);
    return values;
}

// "complete" when a saved state's stored metrics meet the current request at
// its final level: the test a restart makes to reuse it (saved_completion,
// through plan_restart). Decided now, from the saved description alone.
const char* state_status(const SCF& scf, const it::NodeDescription& saved) {
    const auto final = protocols(scf).back();
    if (saved.protocol != final) return "unconverged";
    const auto metrics = it::stored_metrics(saved, {"scf", saved.protocol, 0, "saved"});
    std::vector<std::string> subjects;
    subjects.reserve(metrics.states.size());
    for (const auto& state : metrics.states) subjects.push_back(state.id);
    const auto settings = it::resolve(scf_iteration_request(scf.param), scf.iteration_model(), final, true,
                                      "ground state");
    return it::saved_completion(settings, {"scf", "saved", subjects}, metrics, true) ? "complete" : "unconverged";
}

// The external libraries the ground state used, for the citations printed at
// the end of the log: the flags SCFApplication records (Applications.hpp).
json citations(const SCF& scf) {
    bool pcm = false, libxc = false;
#ifdef MADNESS_HAS_PCM
    pcm = scf.pcm_param.solvent() != "none";
#endif
#ifdef MADNESS_HAS_LIBXC
    libxc = scf.xc.uses_libxc_backend();
#endif
    return {{"dftd3", scf.dispersion.active()}, {"libxc", libxc}, {"pcm", pcm}};
}

// What the ground state of this launch started from, for results.json:
// {"from": "restart"} when it continued (or reused) its saved state, with
// "state_started_from" naming what that state first started from;
// {"from": "seed", "seed": {"kind": ...}} or {"from": "guess"} when it started
// afresh; {"from": "occupied_state"} for frozen virtuals. The seed's kind and
// its folder or file come from the saved state's lineage.
json start_record(const std::string& from, const json& lineage) {
    json start{{"from", from}};
    const auto started = lineage.is_object() ? lineage.value("start", std::string()) : std::string();
    if (from == "restart" && !started.empty()) start["state_started_from"] = started;
    if ((from == "seed" || from == "restart") && started == "seed" && lineage.contains("seed")) {
        const auto& seed = lineage.at("seed");
        json brief{{"kind", seed.value("kind", std::string("unknown"))}};
        for (const auto* key : {"folder", "file", "geometry"})
            if (seed.contains(key)) brief[key] = seed.at(key);
        start["seed"] = brief;
    }
    return start;
}

void report(World& world, const std::filesystem::path& root, const std::filesystem::path& folder, const SCF& scf,
            const std::optional<it::NodeDescription>& occupied, const std::string& started_from) {
    const auto saved = read_node(world, folder);
    cp::records::require(saved.has_value(), "SCF ended without a saved state");
    const auto name = folder.filename().string();
    json metrics = json::object();
    // The occupied source of a frozen-virtuals run was solved under its own
    // request, not this one, so this run does not judge it: no status.
    if (occupied) metrics[ground_state_node(root).filename().string()] = state_metrics(*occupied, nullptr);
    metrics[name] = state_metrics(*saved, state_status(scf, *saved));
    const bool complete = scf.last_calculation_outcome && scf.last_calculation_outcome->complete;
    const auto property = [&](const char* units, const json& value) {
        json p{{"units", units}, {"value_type", "real"}, {"status", complete ? "complete" : "unavailable"}};
        if (complete) p["value"] = value;
        else p["availability"] = {{"value", name + " has not met the requested criteria"}};
        return p;
    };
    json orbitals{{"alpha", tensor_values(scf.aeps)}};
    if (!scf.param.spin_restricted() && scf.param.have_beta()) orbitals["beta"] = tensor_values(scf.beps);
    // Which energies are occupied, and whether they are eigenvalues: with
    // localized orbitals they are diagonal Fock elements.
    auto orbital_energies = property("hartree", orbitals);
    orbital_energies["occupied"] = {{"alpha", scf.param.nalpha()}};
    if (orbitals.contains("beta")) orbital_energies["occupied"]["beta"] = scf.param.nbeta();
    orbital_energies["orbitals"] = scf.param.do_localize() ? "localized" : "canonical";
    json properties{{"total_energy", property("hartree", scf.current_energy)},
                    {"orbital_energies", orbital_energies}};
    // The final energy terms: this launch's evaluation, or, for a reused
    // state, the terms its node keeps (none in a node saved without them).
    auto components = scf_energy_components(scf);
    if (components.is_null()) components = saved->details.value("energy_components", json());
    if (!components.is_null()) properties["energy_components"] = property("hartree", components);
    if (scf.dispersion.active())
        properties["dispersion_energy"] = property("hartree", scf.dispersion.energy(world, scf.molecule));
    const auto request = scf_iteration_request(scf.param);
    const auto final = protocols(scf).back();
    // Every ground-state value comes from the one saved state: the entry
    // carries its convergence once, and the properties carry none.
    json entry{{"calculation_id", "ground_state"}, {"application", "moldft"},
        {"model", scf.param.xc()},
        {"protocol", cp::records::protocol_record(saved->protocol)},
        {"targets", it::results_targets(it::resolve(request, scf.iteration_model(), final, true, "ground state"))},
        {"properties", properties},
        {"citations", citations(scf)},
        {"start", start_record(started_from, saved->lineage)},
        {"state_metrics", metrics}};
    it::add_results_source(entry, name);
    it::write_results_entry(world, root, std::move(entry));
}
} // namespace

namespace {
// The seed a ground state starts from: what the loader reads and what the
// ground state records as its lineage.
struct GroundSeedSource {
    RestartSource source = RestartSource::initial_guess;
    std::string archive_base; // the loader reads <archive_base>.restartdata or .restartaodata; empty: none
    std::string shown;        // for the log
    json lineage;             // what the ground state started from
};

// Find the named seed and check it before anything is read: a seed whose
// geometry is not this molecule's is an error. Collective.
GroundSeedSource ground_seed_source(World& world, const SCF& scf, const std::filesystem::path& root,
                                    const SeedKind kind) {
    namespace fs = std::filesystem;
    GroundSeedSource s;
    const auto check_geometry = [&](const std::string& archive) {
        const auto meta = peek_restartdata(world, archive);
        cp::records::require(meta.has_value(), "the seed " + s.shown + " cannot be read");
        if (compare_geometry(meta->molecule, scf.molecule) == GeometryMatch::same) return;
        // compare_geometry calls a pseudo-atom against an all-electron atom a
        // different composition; say so when that is the difference.
        const auto has_pseudo_atom = [](const Molecule& molecule) {
            for (size_t i = 0; i < molecule.natom(); ++i)
                if (molecule.get_pseudo_atom(i)) return true;
            return false;
        };
        const bool seed_pseudo = has_pseudo_atom(meta->molecule), run_pseudo = has_pseudo_atom(scf.molecule);
        cp::records::require(seed_pseudo == run_pseudo,
                             "the seed " + s.shown +
                                 (seed_pseudo ? " has pseudo-atoms and this molecule has none (all-electron)"
                                              : " is all-electron and this molecule has pseudo-atoms"));
        cp::records::require(false, "the seed " + s.shown + " was made for another geometry than this molecule");
    };
    const auto exists = [&](const std::string& file, bool archive) {
        return cp::detail::on_root(world, [&] {
            return (archive ? restartdata_exists(file) : fs::exists(file)) ? std::string("yes") : std::string("no");
        }) == "yes";
    };
    if (kind == SeedKind::dalton) {
        const auto folder = ground_state_seed(root);
        const auto seed = read_seed(world, folder);
        cp::records::require(seed && seed->lineage.value("source", std::string()) == "dalton",
                             "seed dalton: there is no Dalton seed in seeds/ground_state");
        s.source = RestartSource::restartdata;
        s.archive_base = (it::Node(folder).archive() / "scf").string();
        s.shown = "in seeds/ground_state (Dalton, " + seed->lineage.value("directory", std::string()) + ")";
        check_geometry(s.archive_base + ".restartdata");
        s.lineage = seed->lineage;
        s.lineage["kind"] = "dalton";
        s.lineage["folder"] = "seeds/ground_state";
    } else if (kind == SeedKind::file) {
        std::string file = scf.param.seed_file();
        s.shown = "file " + file;
        s.lineage = {{"kind", "file"}, {"file", file}};
        const auto strip = [&](const std::string& suffix) {
            if (file.size() > suffix.size() && file.ends_with(suffix)) file.resize(file.size() - suffix.size());
        };
        if (file.ends_with(".restartaodata")) {
            // AO projections: re-expanded in the AO basis at this geometry; the
            // file carries no geometry to check.
            cp::records::require(exists(file, false), "seed file: " + file + " does not exist");
            strip(".restartaodata");
            s.source = RestartSource::restartao;
            s.lineage["geometry_check"] = "not available: AO projections carry no geometry";
        } else {
            strip(".00000");
            strip(".restartdata");
            cp::records::require(exists(file + ".restartdata", true),
                                 "seed file: " + scf.param.seed_file() + " is not a MADNESS restart file");
            s.source = RestartSource::restartdata;
            check_geometry(file + ".restartdata");
            s.lineage["geometry_check"] = {{"passed", true}, {"tolerance_bohr", 1e-6}};
        }
        s.archive_base = file;
    } else if (kind == SeedKind::nwchem) {
        // Converted from the NWChem files at every start from it (SCF::initial_guess_from_nwchem).
        s.source = RestartSource::nwchem;
        s.shown = "from NWChem (" + scf.param.nwfile() + ")";
        s.lineage = {{"kind", "nwchem"}, {"file", scf.param.nwfile()}};
    } else {
        throw std::runtime_error("SCF start: no seed named");
    }
    return s;
}

// The seed of a geometry optimization's next geometry: the previous geometry's
// ground state. Unlike a named seed it is meant for another geometry, so the
// check is that the atoms are the same, in the same order, only moved: a
// different composition, or a pseudo-atom against an all-electron atom, is
// still refused.
GroundSeedSource previous_geometry_source(World&, const SCF& scf, const PreviousGeometrySeed& seed) {
    GroundSeedSource s;
    s.source = RestartSource::restartao;
    s.shown = "of geometry " + std::to_string(seed.geometry) + " (states/ground_state, the previous geometry)";
    const auto match = compare_geometry(seed.molecule, scf.molecule);
    if (match == GeometryMatch::different_composition) {
        bool seed_pseudo = false, run_pseudo = false;
        for (size_t i = 0; i < seed.molecule.natom(); ++i) seed_pseudo |= seed.molecule.get_pseudo_atom(i);
        for (size_t i = 0; i < scf.molecule.natom(); ++i) run_pseudo |= scf.molecule.get_pseudo_atom(i);
        cp::records::require(seed_pseudo == run_pseudo,
                             "the seed " + s.shown +
                                 (seed_pseudo ? " has pseudo-atoms and this molecule has none (all-electron)"
                                              : " is all-electron and this molecule has pseudo-atoms"));
        cp::records::require(false, "the seed " + s.shown + " has other atoms than this molecule");
    }
    s.lineage = {{"kind", "previous_geometry"}, {"folder", "states/ground_state"}, {"geometry", seed.geometry},
                 {"geometry_check", {{"same_atoms", true}, {"moved", match == GeometryMatch::displaced}}}};
    return s;
}

// The previous geometry's orbitals re-expanded in the minimal AO basis centred
// on the moved atoms: SCF::restart_aos, from memory instead of restartaodata.
// Collective.
void start_from_previous_geometry(World& world, SCF& scf, const PreviousGeometrySeed& seed) {
    scf.reset_aobasis("sto-3g");
    scf.ao.clear();
    world.gop.fence();
    scf.ao = scf.project_ao_basis(world, scf.aobasis);
    const auto ao_count = static_cast<long>(scf.ao.size());
    cp::records::require(seed.alpha_projections.ndim() == 2 && seed.alpha_projections.dim(0) == ao_count &&
                             seed.alpha_projections.dim(1) == scf.param.nmo_alpha(),
                         "the previous geometry's orbitals do not match this geometry's AO basis or bundle");
    const tensorT overlap = matrix_inner(world, scf.ao, scf.ao);
    const auto expand = [&](const Tensor<double>& projections, int occupied) {
        tensorT c;
        gesvp(world, overlap, projections, c);
        auto functions = transform(world, scf.ao, c, scf.vtol, true);
        truncate(world, functions);
        scf.orthonormalize(world, functions, occupied);
        return functions;
    };
    scf.amo = expand(seed.alpha_projections, scf.param.nalpha());
    scf.aeps = copy(seed.aeps); scf.aocc = copy(seed.aocc); scf.aset = seed.aset;
    if (!scf.param.spin_restricted()) {
        cp::records::require(seed.beta_projections.ndim() == 2 && seed.beta_projections.dim(0) == ao_count &&
                                 seed.beta_projections.dim(1) == (scf.param.have_beta() ? scf.param.nmo_beta() : 0),
                             "the previous geometry's beta orbitals do not match this geometry's bundle");
        scf.bmo = scf.param.have_beta() ? expand(seed.beta_projections, scf.param.nbeta()) : vecfuncT{};
        scf.beps = copy(seed.beps); scf.bocc = copy(seed.bocc); scf.bset = seed.bset;
    }
    scf.last_load_padded = false;
}

// Rank 0. A loose restart file where an older version read one is not read
// now: say so once per file, and how to use it.
void note_ignored_loose_files(const SCF& scf, const std::filesystem::path& root) {
    namespace fs = std::filesystem;
    const fs::path prefix = scf.param.prefix();
    std::string named;
    if (scf.param.seed() == "file") named = fs::path(scf.param.seed_file()).lexically_normal().string();
    std::set<fs::path> seen;
    for (const fs::path& base : {fs::current_path() / prefix, root / prefix.filename()}) {
        for (const std::string suffix : {".restartdata", ".restartaodata"}) {
            const auto file = fs::absolute(base).lexically_normal().string() + suffix;
            const bool present = suffix == ".restartdata" ? fs::exists(file + ".00000") : fs::exists(file);
            if (!present || !seen.insert(file).second || named == file || named == file + ".00000") continue;
            print("Ignored:", file, "is not read; to start from it, set `seed file` and `seed_file", file + "`");
        }
    }
}
} // namespace

std::filesystem::path scf_checkpoint_directory(const SCF& scf) {
    if (!scf.checkpoint_root.empty()) return scf.checkpoint_root;
    return scf.work_dir.empty() ? std::filesystem::current_path() : scf.work_dir;
}

std::filesystem::path scf_checkpoint_archive(World& world, const std::filesystem::path& root, bool frozen) {
    const auto folder = frozen ? virtuals_node(root) : ground_state_node(root);
    cp::records::require(read_node(world, folder).has_value(), "no saved SCF state");
    return it::Node(folder).archive() / "scf.restartdata";
}

namespace {
// The qualified state of a completed SCF, never a step-down state: its bundle
// is exactly the requested one.
it::NodeDescription qualified(World& world, const SCF& scf) {
    cp::records::require(scf.last_node.has_value(), "SCF has no qualified saved state");
    cp::records::require(scf.last_calculation_outcome && scf.last_calculation_outcome->complete,
                         "SCF reference is not a completed requested bundle");
    const auto saved = read_node(world, *scf.last_node);
    cp::records::require(saved.has_value(), "the qualified SCF state is missing");
    const auto& orbitals = saved->details.at("orbitals");
    cp::records::require(orbitals.at("nmo_alpha") == scf.param.nmo_alpha() &&
        orbitals.at("nmo_beta") == (scf.param.have_beta() ? scf.param.nmo_beta() : 0),
        "the saved SCF state is not the requested bundle");
    return *saved;
}
} // namespace

std::filesystem::path scf_checkpoint_archive(World& world, const SCF& scf) {
    (void)qualified(world, scf);
    return it::Node(*scf.last_node).archive() / "scf.restartdata";
}

GroundReference scf_ground_reference(World& world, const SCF& scf) {
    const auto saved = qualified(world, scf);
    return {it::Node(*scf.last_node).archive() / "scf.restartdata", saved.protocol, node_identity(saved)};
}

void report_scf_properties(World& world, const SCF& scf, const Tensor<double>& dipole,
                           const Tensor<double>& gradient, const json& populations) {
    // A run that saved no node (the legacy solve) writes no results.json.
    if ((dipole.size() == 0 && gradient.size() == 0 && populations.empty()) || !scf.last_node) return;
    // Their convergence is the entry's: they come from its one saved state.
    const auto property = [](const char* units, const json& value) {
        return json{{"units", units}, {"value_type", "real"}, {"status", "complete"}, {"value", value}};
    };
    json properties = json::object();
    if (dipole.size() > 0) properties["dipole"] = property("atomic_units", tensor_values(dipole));
    if (gradient.size() > 0) properties["gradient"] = property("hartree/bohr", tensor_values(gradient));
    if (!populations.empty()) properties["populations"] = property("e", populations);
    it::add_results_properties(world, scf_checkpoint_directory(scf), "ground_state", properties);
}

PreviousGeometrySeed previous_geometry_seed(World& world, SCF& scf, const int geometry) {
    const auto root = scf_checkpoint_directory(scf);
    const auto shown = "geometry " + std::to_string(geometry);
    cp::records::require(!scf.param.freeze_occupied(),
                         "a geometry optimization follows the ground state, not frozen virtuals");
    cp::records::require(scf.last_node.has_value() && *scf.last_node == ground_state_node(root),
                         shown + ": the ground state was not saved, so the next geometry has no seed");
    const auto saved = read_node(world, *scf.last_node);
    cp::records::require(saved.has_value() &&
                             compare_geometry(saved_molecule(*saved), scf.molecule) == GeometryMatch::same,
                         shown + ": the saved ground state is not the one solved at this geometry");
    cp::records::require(!scf.amo.empty() && scf.amo.front().k() == FunctionDefaults<3>::get_k(),
                         shown + ": the ground-state orbitals are not at the current protocol");
    PreviousGeometrySeed seed;
    seed.geometry = geometry;
    seed.molecule = scf.molecule;
    // The minimal AO basis at this geometry, as SCF::save_mos projects on it.
    scf.reset_aobasis("sto-3g");
    scf.ao.clear();
    world.gop.fence();
    scf.ao = scf.project_ao_basis(world, scf.aobasis);
    seed.alpha_projections = matrix_inner(world, scf.ao, scf.amo);
    seed.aeps = copy(scf.aeps); seed.aocc = copy(scf.aocc); seed.aset = scf.aset;
    if (!scf.param.spin_restricted()) {
        seed.beta_projections = scf.bmo.empty() ? tensorT(static_cast<long>(scf.ao.size()), 0l)
                                                : matrix_inner(world, scf.ao, scf.bmo);
        seed.beps = copy(scf.beps); seed.bocc = copy(scf.bocc); seed.bset = scf.bset;
    }
    return seed;
}

std::vector<std::string> saved_states_of_other_kinds(World& world, const std::filesystem::path& root) {
    const auto text = cp::detail::on_root(world, [&] {
        namespace fs = std::filesystem;
        json names = json::array();
        if (fs::exists(fs::symlink_status(virtuals_node(root)))) names.push_back("states/virtuals");
        const auto response = root / "states" / "response";
        if (fs::is_directory(response)) {
            std::vector<std::string> found;
            for (const auto& entry : fs::directory_iterator(response))
                found.push_back("states/response/" + entry.path().filename().string());
            std::sort(found.begin(), found.end());
            for (auto& name : found) names.push_back(std::move(name));
        }
        return names.dump();
    });
    return json::parse(text).get<std::vector<std::string>>();
}

std::optional<SavedOptimization> saved_optimization(World& world, const std::filesystem::path& root) {
    const auto saved = read_node(world, ground_state_node(root));
    if (!saved || saved->kind != "ground_state" || !saved->details.contains("optimization")) return std::nullopt;
    const auto& record = saved->details.at("optimization");
    const auto complete = [&] {
        if (!record.is_object() || !record.contains("start") || !record.at("start").is_object() ||
            !record.at("start").contains("atoms") || !record.value("geometry", json()).is_number_integer() ||
            !record.value("step", json()).is_number_integer())
            return false;
        if (record.at("step").get<int>() == 0) return !record.contains("previous_step");
        const auto& previous = record.value("previous_step", json());
        return previous.is_object() && previous.value("step", json()).is_number_integer() &&
               previous.value("energy", json()).is_number() && previous.value("coordinates", json()).is_array() &&
               previous.value("gradient", json()).is_array();
    };
    cp::records::require(complete(), "the saved ground state's geometry-optimization record is incomplete: " +
                                         it::record_file(ground_state_node(root) / "archive").string());
    return SavedOptimization{record, saved_molecule(*saved)};
}

std::string optimization_start_refusal(World& world, const std::filesystem::path& root, const Molecule& input) {
    const auto saved = read_node(world, ground_state_node(root));
    // A state saved with its optimization's record is judged by that record
    // (madqc's moldft_lib::optimize); this stop is for one saved without it.
    if (!saved || saved->kind != "ground_state" || saved->details.contains("optimization")) return {};
    const auto& lineage = saved->lineage;
    const bool optimized = lineage.is_object() && lineage.value("start", std::string()) == "seed" &&
        lineage.contains("seed") && lineage.at("seed").value("kind", std::string()) == "previous_geometry";
    if (!optimized || compare_geometry(saved_molecule(*saved), input) == GeometryMatch::same) return {};
    return "this run folder holds an optimized geometry: its ground state was saved at the final geometry of an "
           "earlier geometry optimization (geometry " +
           std::to_string(lineage.at("seed").value("geometry", 0) + 1) +
           "), not at the geometry of this input. The final geometry is recorded in " + (root / "results.json").string() +
           " (calculations: ground_state, properties: geometry_optimization, final_geometry). To optimize again, use "
           "a new output prefix.";
}

bool has_saved_ground_state(World& world, const std::filesystem::path& root) {
    return read_node(world, ground_state_node(root)).has_value();
}

void require_scf_restart(World& world, const std::filesystem::path& root) {
    cp::records::require(has_saved_ground_state(world, root), "--continue needs a saved ground state");
}

void inspect_scf(World&, const std::filesystem::path&, const CalculationParameters&) {
    // It returns as a loop over the node descriptions of a run.
    throw std::runtime_error("inspection of saved states is not available in this version");
}

// The single recursive call qualifies an ordinary occupied source; that branch
// explicitly clears freeze_occupied, so recursion is bounded to one level.
// NOLINTNEXTLINE(misc-no-recursion)
double run_scf(World& world, SCF& scf, const PreviousGeometrySeed* previous_geometry, std::size_t* updates,
               const json* optimization) {
    if (updates) *updates = 0;
    scf.last_node.reset();
    scf.last_calculation_outcome.reset();
    cp::records::require(scf.param.restart() != "read_only", "read_only is inspection, not a solver request");
    const auto request = scf_iteration_request(scf.param);
    const auto ladder = protocols(scf);
    // Validate the request at every level before any work; warn once about
    // final-level targets below the protocol floor.
    for (std::size_t i = 0; i < ladder.size(); ++i) {
        const bool final_level = i + 1 == ladder.size();
        const auto settings = it::resolve(request, scf.iteration_model(), ladder[i], final_level, "ground state");
        if (final_level && world.rank() == 0 &&
            it::prints(it::verbosity(scf.param.print_level()), it::needed::targets_below_floor))
            it::write_targets_below_floor(std::cout, "SCF", scf.param.freeze_occupied() ? "virtuals" : "ground_state",
                                     settings);
    }
    const auto root = scf_checkpoint_directory(scf);
    it::require_current_run_folder(world, root);
    it::TimingCollector<> timing;
    timing.begin("run", {{"clock_scope", "driver_rank"}});
    timing.begin("scf", {{"calculation_id", "ground_state"}});
    // Occupied qualification recurses once with freeze_occupied cleared.
    // NOLINTNEXTLINE(misc-no-recursion)
    const auto measured = [&](const char* name, auto&& operation, const json& context = json::object()) {
        timing.begin(name, context);
        // A failed operation leaves its scope open for the failure snapshot.
        if constexpr (std::is_void_v<std::invoke_result_t<decltype(operation)>>) {
            operation();
            timing.end();
        } else {
            auto result = operation();
            timing.end();
            return result;
        }
    };
    const auto observe_iteration = [&](const it::IterationInfo& info, const it::IterationTiming& interval) {
        if (updates) ++*updates;
        json children = json::array();
        for (const auto& [name, seconds] : interval.steps)
            children.push_back({{"name", name}, {"seconds", seconds}});
        timing.append({{"name", "iteration"}, {"iteration", info.iteration},
            {"task_id", info.task_id},
            {"seconds", interval.seconds}, {"children", children}});
    };
    const auto publish_timing = [&](const std::string& failure = {}) {
        const it::Execution execution{static_cast<std::size_t>(world.size()),
                                      static_cast<std::size_t>(ThreadPool::size() + 1)};
        it::write_timing_entry(world, root, it::timing_entry(it::launch_started_at(), execution, timing.record(), failure));
    };
    // NOLINTNEXTLINE(misc-no-recursion)
    const auto execute = [&]() -> double {
        const bool frozen = scf.param.freeze_occupied();
        const std::string task = frozen ? "virtuals" : "scf";
        const std::string context = "scf-physical-v1";
        // Where the ground state starts: its saved state, unless `restart
        // none`; else the seed the input names; else the guess (GroundStart.h).
        const auto restart_use = saved_state_use_from_string(scf.param.restart());
        const auto seed_kind = seed_kind_from_string(scf.param.seed());
        // A geometry optimization's next geometry starts from the previous
        // geometry's orbitals, and its save replaces that geometry's state.
        cp::records::require(!frozen || (!previous_geometry && !optimization),
                             "a geometry optimization follows the ground state, not frozen virtuals");
        // The optimization's record, kept in every save of this ground state.
        const json record = optimization ? *optimization : json();
        const bool skip_saved = !frozen && (restart_use == SavedStateUse::none || previous_geometry);
        const auto folder = frozen ? virtuals_node(root) : ground_state_node(root);
        // The node's launch row is written once this launch is known to belong
        // to the node: after its saved state was planned and not refused.
        bool launch_header_written = false;
        const auto launch_header = [&] {
            if (launch_header_written) return;
            write_launch_header(world, folder);
            launch_header_written = true;
        };
        timing.begin("prepare");
        scf.xc.initialize(scf.param.xc(), !scf.param.spin_restricted(), world, false);
        scf.dispersion = DispersionCorrection(scf.param.dispersion(), scf.param.xc(),
                                            scf.param.dispersion_functional(), scf.param.dispersion_atm());

        // The virtuals node's lineage is the identity of the ground state it was solved in.
        json lineage;
        std::optional<it::NodeDescription> occupied_saved;
        std::shared_ptr<SCF> occupied;
        if (frozen) {
            cp::records::require(restart_use != SavedStateUse::none, "frozen SCF requires an occupied checkpoint");
            cp::records::require(has_saved_ground_state(world, root) || seed_kind != SeedKind::none,
                                 "frozen SCF requires a saved ground state or a named seed");
            auto p = scf.param;
            p.set_user_defined_value("freeze_occupied", false);
            p.set_user_defined_value("nvalpha", 0); p.set_user_defined_value("nvbeta", 0);
            p.set_user_defined_value("nmo_alpha", p.nalpha()); p.set_user_defined_value("nmo_beta", p.nbeta());
            p.set_user_defined_value("nv_extra", 0);
            p.set_user_defined_value("restart", std::string("auto"));
            occupied = std::make_shared<SCF>(world, p, scf.molecule, scf.pcm_param);
            occupied->work_dir = scf.work_dir;
            occupied->checkpoint_root = root;
            // NOLINTNEXTLINE(misc-no-recursion)
            measured("occupied_reference", [&] { run_scf(world, *occupied); });
            cp::records::require(occupied->last_calculation_outcome->complete, "occupied SCF does not satisfy the current request");
            occupied_saved = qualified(world, *occupied);
            lineage = node_identity(*occupied_saved);
        }
        prepare(world, scf, ladder.front());
        timing.end();
        // A ground state records what it started from as its lineage: the seed
        // with its source, or the guess. A restart keeps the lineage of the
        // state it continues, which the reuse check compares.
        std::optional<GroundStart> ground_start;
        if (!frozen) {
            const auto previous = read_node(world, folder);
            ground_start = decide_ground_start(restart_use, seed_kind, previous.has_value());
            if (previous_geometry) {
                ground_start = GroundStart{};
                ground_start->source = GroundStartSource::seed;
            }
            if (previous && !skip_saved) lineage = previous->lineage;
            if (world.rank() == 0) {
                note_ignored_loose_files(scf, root);
                if (ground_start->saved_state_ignored && !previous_geometry)
                    print("Saved state ignored: restart none; the next save replaces states/ground_state");
            }
        }
        // What this launch starts from, for results.json (start_record).
        std::string started_from = frozen ? "occupied_state" : "restart";
        const int target_alpha = scf.param.nmo_alpha(), target_beta = scf.param.nmo_beta();
        std::size_t start = 0;
        std::size_t previous_updates = 0;
        bool padded_or_new = false;
        // A saved state with more orbitals than requested is an unfinished
        // step-down at the first level: continue the step-down from it.
        std::optional<it::NodeDescription> step_down;
        {
            SCFCheckpoint binding(world, scf, folder, {task, context}, lineage, record);
            const auto saved = binding.saved();
            if (!skip_saved && saved && saved->details.at("orbitals").at("nmo_alpha").get<int>() > target_alpha &&
                saved->protocol == ladder.front() && saved->lineage == lineage)
                step_down = saved;
            else if (!skip_saved) {
                const auto restart = measured("checkpoint_planning", [&] { return binding.plan(ladder, request); });
                // A reused state writes nothing until the launch is accepted
                // (it::hold_launch_writes; madqc arms it when a later step can
                // still refuse the launch).
                if (restart.plan.action == it::RestartAction::reuse) it::hold_launch_writes();
                launch_header();
                if (restart.plan.action != it::RestartAction::fresh) {
                    start = restart.plan.start_protocol;
                    measured("prepare", [&] { prepare(world, scf, ladder[start]); });
                    measured("load", [&] { binding.load(restart); }, {{"task_id", task}});
                    previous_updates = restart.plan.updates_at_protocol;
                    if (!frozen && world.rank() == 0 &&
                        it::prints(it::verbosity(scf.param.print_level()), it::needed::start_source))
                        print("Start: ground state, from its saved state in states/ground_state (restart)");
                    const auto& orbitals = restart.saved->details.at("orbitals");
                    padded_or_new = orbitals.at("nmo_alpha").get<int>() < target_alpha ||
                        (scf.param.have_beta() && orbitals.at("nmo_beta").get<int>() < target_beta);
                    if (restart.plan.action == it::RestartAction::reuse) {
                        measured("publish_results", [&] { report(world, root, folder, scf, occupied_saved, started_from); });
                        return scf.current_energy;
                    }
                } else padded_or_new = true;
            } else padded_or_new = true;
            if (padded_or_new && frozen)
                measured("load_guess", [&] { binding.load_guess(ground_state_node(root)); });
            else if (padded_or_new && (skip_saved || !saved)) {
                // The ground state starts from the named seed or from the guess;
                // nothing else is read.
                MADNESS_CHECK_THROW(ground_start && ground_start->source != GroundStartSource::saved_state,
                                    "SCF start: no saved state to restart from");
                const bool from_seed = ground_start->source == GroundStartSource::seed;
                started_from = from_seed ? "seed" : "guess";
                timing.begin(from_seed ? "seed" : "initial_guess");
                const auto source = previous_geometry ? previous_geometry_source(world, scf, *previous_geometry)
                                  : from_seed ? ground_seed_source(world, scf, root, ground_start->seed)
                                              : GroundSeedSource{};
                if (world.rank() == 0 && it::prints(it::verbosity(scf.param.print_level()), it::needed::start_source))
                    print(from_seed ? "Start: ground state, from the seed " + source.shown
                                    : std::string("Start: ground state, from the guess") +
                                          (it::earlier_layout(folder)
                                               ? " (" + it::earlier_layout_note(frozen ? "states/virtuals"
                                                                                      : "states/ground_state") + ")"
                                               : std::string()));
                RestartPlan guess;
                guess.mode = from_seed ? RestartMode::iterate : RestartMode::none;
                guess.source = from_seed ? source.source : RestartSource::initial_guess;
                guess.protocol_start = 0; guess.iterate = true;
                scf.ao = scf.project_ao_basis(world, scf.aobasis);
                if (previous_geometry) start_from_previous_geometry(world, scf, *previous_geometry);
                else if (source.archive_base.empty()) scf.get_initial_orbitals(world, guess);
                else {
                    // The loaders take their file name from prefix; the seed is
                    // only read, and the parameters are restored as they were.
                    const auto parameters = scf.param;
                    try {
                        scf.param.set_user_defined_value("prefix", source.archive_base);
                        scf.get_initial_orbitals(world, guess);
                    } catch (...) { scf.param = parameters; throw; }
                    scf.param = parameters;
                }
                if (guess.source == RestartSource::restartdata) {
                    const auto defaults = [](int n, int occupied_count) {
                        tensorT values(n);
                        for (int i = 0; i < occupied_count; ++i) values[i] = 1.0;
                        return values;
                    };
                    scf.aocc = defaults(scf.param.nmo_alpha(), scf.param.nalpha());
                    if (scf.param.have_beta()) scf.bocc = defaults(scf.param.nmo_beta(), scf.param.nbeta());
                    scf.apply_explicit_occupations(world);
                    scf.aset = scf.group_orbital_sets(world, scf.aeps, scf.aocc, scf.param.nmo_alpha());
                    if (scf.param.have_beta()) scf.bset = scf.group_orbital_sets(world, scf.beps, scf.bocc, scf.param.nmo_beta());
                }
                lineage = from_seed ? json{{"start", "seed"}, {"seed", source.lineage}} : json{{"start", "guess"}};
                padded_or_new = guess.source == RestartSource::initial_guess || scf.last_load_padded;
                scf.converged_for_thresh = scf.converged_for_dconv = 1e10;
                scf.last_calculation_outcome = CalculationOutcome{false, "fresh_evaluation_required"};
                timing.end();
            }
        }
        if (!step_down) launch_header();
        // The nv_extra step-down: converge extra virtuals first, then drop them
        // stepwise. Each stage saves into the same node as an unfinished state
        // with its larger bundle; the final save replaces it.
        const int extra = padded_or_new ? scf.param.nv_extra() : 0;
        if ((extra > 0 || step_down) && start == 0) {
            cp::records::require(scf.param.nv_its() >= 0, "negative virtual preparation budget");
            auto prep_request = request; prep_request.max_updates = scf.param.nv_its();
            const int step = scf.param.nv_step() > 0 ? scf.param.nv_step() : std::max(scf.param.nv_extra(), 1);
            int count = step_down ? step_down->details.at("orbitals").at("nmo_alpha").get<int>() : target_alpha + extra;
            const json schedule{{"nv_extra", scf.param.nv_extra()}, {"nv_step", scf.param.nv_step()},
                {"nv_its", scf.param.nv_its()}, {"target_alpha", target_alpha}, {"target_beta", target_beta},
                {"protocol", cp::records::protocol_record(ladder.front())}};
            // In memory only: a step-down stage never compares with the final bundle.
            const auto preparation_context = context + ":preparation:" + schedule.dump();
            // Each membership is a separate solve, so a change is never measured
            // against the state of another bundle.
            scf.param.set_user_defined_value("nmo_alpha", count);
            if (scf.param.have_beta()) scf.param.set_user_defined_value("nmo_beta", target_beta + count - target_alpha);
            if (!step_down) resize_bundle(world, scf, count, target_beta + count - target_alpha);
            std::size_t preparation_updates = 0;
            if (step_down) {
                timing.begin("orbital_preparation", {{"orbitals_alpha", count}, {"task_id", task},
                    {"protocol", cp::records::protocol_record(ladder.front())}});
                SCFCheckpoint first(world, scf, folder, {task, preparation_context}, lineage, record);
                const auto restart = measured("checkpoint_planning", [&] { return first.plan({ladder.front()}, prep_request); });
                launch_header();
                measured("load", [&] { first.load(restart, true); }); // intermediate step-down reporting only
                // A step-down state is never a qualified result.
                scf.last_calculation_outcome = CalculationOutcome{false, "fresh_evaluation_required"};
                scf.last_node.reset();
                preparation_updates = restart.plan.updates_at_protocol;
                const auto settings = scf_scientific_settings(scf);
                // level_finished only chooses the next, smaller bundle; a step-down state is never reused.
                if (step_down->level_finished && step_down->settings == settings && scf_settings_allow_reuse(settings)) {
                    if (world.rank() == 0 && scf.param.print_level() > 0)
                        print("Completed step-down bundle; continue with a smaller orbital bundle.");
                    count = std::max(target_alpha, count - step);
                    preparation_updates = 0;
                } else if (world.rank() == 0 && scf.param.print_level() > 0) {
                    print("Continue the step-down on the loaded orbital bundle.");
                }
                timing.end();
            }
            for (; count > target_alpha; count = std::max(target_alpha, count - step)) {
                timing.begin("orbital_preparation", {{"orbitals_alpha", count},
                    {"protocol", cp::records::protocol_record(ladder.front())}});
                timing.begin("prepare");
                resize_bundle(world, scf, count, target_beta + count - target_alpha);
                scf.reset_aobasis("sto-3g"); scf.ao = scf.project_ao_basis(world, scf.aobasis);
                SCFCheckpoint binding(world, scf, folder, {task, preparation_context}, lineage, record);
                auto control = binding.control(prep_request, ladder.front(), false, preparation_updates);
                control.preparing_virtuals = true;
                control.timing_observer = observe_iteration;
                timing.end();
                const auto decision = measured("task", [&] {
                    return frozen ? scf.solve_virtuals(world, control) : scf.solve(world, control);
                }, {{"task_id", task}});
                timing.end();
                cp::records::require(decision.action == it::Action::finish_protocol, "SCF virtual preparation stopped; endpoint saved");
                preparation_updates = 0;
            }
            resize_bundle(world, scf, target_alpha, target_beta);
        }
        for (std::size_t stage = start; stage < ladder.size(); ++stage) {
            timing.begin("protocol", {{"protocol", cp::records::protocol_record(ladder[stage])}});
            timing.begin("prepare");
            prepare(world, scf, ladder[stage]);
            if (stage > start) scf.project(world);
            if (occupied) {
                const auto restore = [&](const vecfuncT& source, vecfuncT& target,
                                         const tensorT& source_eps, tensorT& target_eps) {
                    auto functions = copy(world, source);
                    if (ladder[stage] != ladder.back()) {
                        for (auto& function : functions)
                            function = madness::project(function, ladder[stage].k, ladder[stage].thresh, false);
                        world.gop.fence();
                    }
                    std::copy(functions.begin(), functions.end(), target.begin());
                    for (std::size_t i = 0; i < source_eps.size(); ++i)
                        target_eps[static_cast<long>(i)] = source_eps[static_cast<long>(i)];
                };
                restore(occupied->amo, scf.amo, occupied->aeps, scf.aeps);
                if (scf.param.have_beta()) {
                    restore(occupied->bmo, scf.bmo, occupied->beps, scf.beps);
                }
                scf.current_energy = occupied->current_energy;
            }
            scf.reset_aobasis("sto-3g"); scf.ao.clear(); world.gop.fence();
            scf.ao = scf.project_ao_basis(world, scf.aobasis);
            SCFCheckpoint binding(world, scf, folder, {task, context}, lineage, record);
            auto control = binding.control(request, ladder[stage], stage + 1 == ladder.size(),
                                                 stage == start ? previous_updates : 0);
            control.timing_observer = observe_iteration;
            timing.end();
            const auto decision = measured("task", [&] {
                return frozen ? scf.solve_virtuals(world, control) : scf.solve(world, control);
            }, {{"task_id", task}});
            timing.end();
            if (decision.action != it::Action::finish_protocol) break;
        }
        cp::records::require(scf.last_node.has_value(), "SCF ended without a saved endpoint");
        measured("publish_results", [&] { report(world, root, folder, scf, occupied_saved, started_from); });
        return scf.current_energy;
    };
    try {
        const auto energy = execute();
        timing.end(); // scf
        timing.end(); // run
        publish_timing();
        return energy;
    } catch (...) {
        const auto original = std::current_exception();
        std::string reason = "unknown SCF failure";
        try { std::rethrow_exception(original); }
        catch (const std::exception& error) { reason = error.what(); }
        catch (...) {}
        // A refused launch writes nothing into the run folder.
        bool refused = false;
        try { std::rethrow_exception(original); }
        catch (const cp::records::Refused&) { refused = true; }
        catch (...) {}
        if (!refused) {
            try { publish_timing(reason); } catch (...) {} // preserve the solver/publication failure
        }
        std::rethrow_exception(original);
    }
}

double MolecularEnergy::value(const Tensor<double>& x) {
    if (!calc.param.scf_input_owner || calc.checkpoint_observer) return legacy_value(x);
    calc.molecule.set_all_coords(x.reshape(static_cast<long>(calc.molecule.natom()), 3));
    return run_scf(world, calc);
}
} // namespace madness
