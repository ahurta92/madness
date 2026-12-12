#include "GroundState.hpp"
#include "solvers/saved_fock.hpp"

#include <madness/chem/Restart.h>
#include <madness/chem/SCFOperators.h>
#include <madness/chem/xcfunctional.h>
#include <madness/tensor/tensor_json.hpp>
#include <madness/world/MADworld.h>

#include "broadcast_json.hpp"
#include "solvers/function_hdf5_io.hpp"   // HDF5 blob archive (no-op without MADNESS_HAS_HDF5)
#include <madness/misc/info.h>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <vector>

namespace molresponse_v3 {

using namespace madness;

// ---------------------------------------------------------------------------
// Construction
// ---------------------------------------------------------------------------

GroundState::GroundState(World& world, std::shared_ptr<SCF> scf)
    : scf_(std::move(scf)),
      original_k_(FunctionDefaults<3>::get_k()),
      current_k_(FunctionDefaults<3>::get_k()) {
    // from_archive overwrites original_k_/current_k_ with the archive's k right
    // after this; the FunctionDefaults reads here are just safe initializers.
}

GroundState GroundState::from_archive(World& world,
                                       const std::string& archive_path,
                                       const Molecule& molecule,
                                       const CalculationParameters* verified_parameters,
                                       const PCMParameters* verified_pcm,
                                       const std::optional<SavedOccupation>& occupation) {
    // Step 1: Read archive header to get L, xc, nmo_alpha, spin_restricted
    auto header = read_archive_header(world, archive_path);

    // Step 2: Build CalculationParameters with values from the archive.
    // SCF::load_mos checks L == param.L(), so we must set L correctly.
    // SCF constructor calls set_derived_values(molecule) which computes
    // nalpha/nbeta from nuclear charge + nopen.
    CalculationParameters params;
    if (verified_parameters) params = *verified_parameters;
    params.set_user_defined_value("l", header.L);
    params.set_user_defined_value("xc", header.xc);

    // Derive prefix from archive path: strip ".restartdata" suffix
    std::string prefix = archive_path;
    auto pos = prefix.rfind(".restartdata");
    if (pos != std::string::npos) {
        prefix = prefix.substr(0, pos);
    }
    params.set_user_defined_value("prefix", prefix);
    // Workaround for QCCalculationParametersBase::tostring<std::string>
    // case-folding: re-set the prefix value directly via the QCParameter
    // struct so the original path case is preserved (paths like
    // /home/User/Projects/... would otherwise lowercase, breaking
    // SCF::load_mos's archive lookup).
    params.get_parameter("prefix").set_user_defined_value(prefix);

    if (world.rank() == 0) {
        print("ARCHIVE_HEADER: spin_restricted=", header.spin_restricted,
              " nmo_alpha=", header.nmo_alpha, " L=", header.L,
              " k=", header.k, " xc=", header.xc);
    }

    // Electron bookkeeping (review io finding): set_derived_values computes
    // nalpha/nbeta from Z + charge + nopen, and SCF::load_mos reads EXACTLY
    // param.nmo_alpha() orbitals — with the neutral default a charged species
    // silently DROPS its HOMO (anion) or mis-derives nopen. The archive side
    // knows the truth: closed shell nelec = 2*nmo_alpha exactly; open shell
    // takes nalpha/nbeta from the ground-state node (`occupation`).
    const double Z = molecule.total_nuclear_charge();
    if (verified_parameters) {
        MADNESS_CHECK_THROW(header.spin_restricted == params.spin_restricted() &&
            header.nmo_alpha == static_cast<unsigned int>(params.nmo_alpha()) &&
            header.L == verified_parameters->L() && header.xc == verified_parameters->xc(),
            "response archive does not match its qualified SCF parameters");
        MADNESS_CHECK_THROW(molecule.n_core_orb_all() == 0 ||
            (header.nmo_alpha == static_cast<unsigned int>(params.nalpha()) &&
             (!params.have_beta() || params.nmo_beta() == params.nbeta())),
            "native core-orbital trimming is not supported for a response reference with virtuals");
        // Response equations use the occupied prefix, not the number of
        // functions in a bundle that may also contain prepared virtuals.
        params.set_user_defined_value("nmo_alpha", params.nalpha());
        params.set_user_defined_value("nmo_beta", params.nbeta());
        params.set_user_defined_value("nvalpha", 0);
        params.set_user_defined_value("nvbeta", 0);
        params.set_user_defined_value("freeze_occupied", false);
    } else if (header.spin_restricted) {
        const double charge = Z - 2.0 * static_cast<double>(header.nmo_alpha);
        params.set_user_defined_value("charge", charge);
        if (world.rank() == 0 && std::abs(charge) > 1e-6)
            print("ARCHIVE_HEADER: inferred total charge =", charge,
                  " (nelec =", 2 * header.nmo_alpha, ")");
    } else {
        MADNESS_CHECK_THROW(occupation.has_value(),
            "an open-shell ground-state archive needs its occupation from the ground-state node "
            "(madness::saved_occupation); the archive alone does not hold nalpha and nbeta");
        // The charge the ground state was solved with; nopen then gives the
        // spin split, as in the ground-state input.
        const long na = occupation->nalpha, nb = occupation->nbeta;
        const double charge = occupation->charge;
        params.set_user_defined_value("charge", charge);
        params.set_user_defined_value("nopen", static_cast<int>(na - nb));
        if (world.rank() == 0)
            print("ARCHIVE_HEADER: open-shell from the ground-state node: nalpha=", na,
                  " nbeta=", nb, " nopen=", na - nb, " charge=", charge);
    }

    // Step 3: Construct SCF (calls set_derived_values internally)
    auto scf = std::make_shared<SCF>(world, params, molecule,
                                    verified_pcm ? *verified_pcm : PCMParameters{});

    // Step 4+5: Build GroundState, then load the orbitals through the family-
    // aware loader (native SCF::load_mos, or the HDF5 blob).
    GroundState gs(world, scf);
    gs.archive_path_ = archive_path;
    gs.load_orbitals(world);
    gs.original_k_ = header.k;
    gs.current_k_ = header.k;
    return gs;
}

GroundState::ArchiveHeader
GroundState::read_archive_header(World& world,
                                  const std::string& archive_path) {
    // The header layout is owned by RestartMetadata (madness/chem/Restart.h),
    // which SCF::save_mos and SCF::load_mos also go through -- so this no longer
    // mirrors a field order by hand and cannot drift out of lockstep with
    // moldft. It reads whatever versions RestartMetadata supports (4 and 5), so
    // ground-state archives written before the header grew its version-5 tail
    // still work here unchanged.
    ArchiveHeader h;
    RestartMetadata meta;
    unsigned int nmo_alpha_read = 0;
    if (archive_is_hdf5(world, archive_path)) {
#ifdef MADNESS_HAS_HDF5
        try {
            load_parallel_archive_hdf5(world, archive_path + ".h5", [&](auto& ar) {
                meta.read(ar);
                ar & nmo_alpha_read;
            });
        } catch (const std::exception& e) {
            throw std::runtime_error(
                "GroundState::read_archive_header: cannot read the header of " +
                archive_path + ".h5: " + e.what());
        }
#else
        throw std::runtime_error("GroundState::read_archive_header: " + archive_path +
                                 ".h5 found but this build has no HDF5 support");
#endif
    } else {
        archive::ParallelInputArchive<archive::BinaryFstreamInputArchive>
            ar(world, native_archive_name(archive_path));
        try {
            meta.read(ar);
        } catch (const std::exception& e) {
            throw std::runtime_error(
                "GroundState::read_archive_header: cannot read the header of " +
                archive_path + ": " + e.what() +
                ". Regenerate the ground-state archive with a matching moldft.");
        }
        // nmo_alpha directly follows the header (needed to infer nopen)
        ar & nmo_alpha_read;
    }

    h.version = meta.version;
    h.energy = meta.current_energy;
    h.spin_restricted = meta.spin_restricted;
    h.L = meta.L;
    h.k = meta.k;
    h.xc = meta.xc;
    h.localize_method = meta.localize;
    h.converged_for_thresh = meta.converged_for_thresh;

    // The response code expects moldft orbitals. A nemo archive stores the
    // regularized F = psi/R under the same filename, and before version 5 the
    // header carried nothing to tell them apart; now it does, so say so rather
    // than silently building a response on the wrong functions. Version-4
    // archives report "unknown" and are accepted, exactly as before.
    if (not meta.representation_matches(Representation::mo)) {
        throw std::runtime_error(
            "GroundState::read_archive_header: " + archive_path +
            " holds '" + madness::to_string(meta.representation) + "' functions, but the response "
            "code needs moldft orbitals ('mo').");
    }

    h.nmo_alpha = nmo_alpha_read;
    return h;
}

bool GroundState::archive_is_hdf5(World& world, const std::string& archive_path) {
    int is_h5 = 0;
    if (world.rank() == 0) {
        namespace fs = std::filesystem;
        const bool native = fs::exists(archive_path + ".00000") || fs::exists(archive_path);
        is_h5 = (!native && fs::exists(archive_path + ".h5")) ? 1 : 0;
    }
    world.gop.broadcast(is_h5, 0);
    return is_h5 == 1;
}

void GroundState::load_orbitals(World& world) {
    if (!archive_is_hdf5(world, archive_path_)) {
        scf_->load_mos(world);
        return;
    }
#ifdef MADNESS_HAS_HDF5
    RestartMetadata meta;
    load_parallel_archive_hdf5(world, archive_path_ + ".h5", [&](auto& ar) {
        meta.read(ar);
        unsigned int na = 0;
        ar & na;
        ar & scf_->aeps & scf_->aocc & scf_->aset;
        scf_->amo.resize(na);
        for (unsigned int i = 0; i < na; ++i) ar & scf_->amo[i];
        scf_->bmo.clear();
        if (!meta.spin_restricted) {
            unsigned int nb = 0;
            ar & nb;
            ar & scf_->beps & scf_->bocc & scf_->bset;
            scf_->bmo.resize(nb);
            for (unsigned int i = 0; i < nb; ++i) ar & scf_->bmo[i];
        }
    });
    if (meta.L != scf_->param.L())
        throw std::runtime_error("GroundState::load_orbitals: box L in " + archive_path_ +
                                 ".h5 (" + std::to_string(meta.L) + ") differs from the run's L (" +
                                 std::to_string(scf_->param.L()) + ")");
    // Same post-processing as SCF::load_mos: bring the orbitals to the ACTIVE
    // thresh / k (prepare() re-projects again on protocol climbs).
    auto fix = [&](std::vector<real_function_3d>& mo) {
        if (mo.empty()) return;
        const double t = FunctionDefaults<3>::get_thresh();
        if (mo[0].thresh() * 0.999 > t) set_thresh(world, mo, t);
        const int k = FunctionDefaults<3>::get_k();
        if (mo[0].k() != k)
            for (auto& f : mo) f = madness::project(f, k, t, false);
    };
    fix(scf_->amo);
    fix(scf_->bmo);
    scf_->current_energy       = meta.current_energy;
    scf_->converged_for_thresh = meta.converged_for_thresh;
    scf_->converged_for_dconv  = meta.converged_for_dconv;
    if (world.rank() == 0)
        print("loaded ", scf_->amo.size(), " alpha MOs from ", archive_path_ + ".h5",
              " (HDF5 blob) with thresh and k: ", scf_->amo[0].thresh(), scf_->amo[0].k());
#else
    throw std::runtime_error("GroundState::load_orbitals: HDF5 archive requested but this "
                             "build has no HDF5 support");
#endif
}

void GroundState::save_archive_hdf5(World& world, const std::string& path) const {
#ifdef MADNESS_HAS_HDF5
    RestartMetadata meta;
    meta.current_energy       = scf_->current_energy;
    meta.spin_restricted      = scf_->param.spin_restricted();
    meta.L                    = scf_->param.L();
    meta.k                    = scf_->amo.empty() ? FunctionDefaults<3>::get_k() : scf_->amo[0].k();
    meta.molecule             = scf_->molecule;
    meta.xc                   = scf_->param.xc();
    meta.localize             = scf_->param.localize_method();
    meta.converged_for_thresh = scf_->converged_for_thresh;
    meta.converged_for_dconv  = scf_->converged_for_dconv;
    meta.representation       = Representation::mo;
    meta.ncf                  = scf_->restart_ncf;
    meta.eprec                = scf_->molecule.parameters.eprec();
    meta.madness_version      = MADNESS_PACKAGE_VERSION;
    save_parallel_archive_hdf5(world, path, /*deflate=*/0, [&](auto& ar) {
        meta.write(ar);
        ar & static_cast<unsigned int>(scf_->amo.size());
        ar & scf_->aeps & scf_->aocc & scf_->aset;
        for (const auto& f : scf_->amo) ar & f;
        if (!meta.spin_restricted) {
            ar & static_cast<unsigned int>(scf_->bmo.size());
            ar & scf_->beps & scf_->bocc & scf_->bset;
            for (const auto& f : scf_->bmo) ar & f;
        }
    });
    if (world.rank() == 0)
        print("GroundState: wrote HDF5 archive ", path, " (", scf_->amo.size(), " alpha MOs)");
#else
    (void)world; (void)path;
    throw std::runtime_error("GroundState::save_archive_hdf5: this build has no HDF5 support");
#endif
}

// ---------------------------------------------------------------------------
// Response-specific preparation
// ---------------------------------------------------------------------------

void GroundState::prepare(World& world, double vtol,
                           const poperatorT& coulop,
                           const std::string& fock_json_file,
                           bool verbose) {
    auto target_k = FunctionDefaults<3>::get_k();
    auto thresh = FunctionDefaults<3>::get_thresh();

    // Reload pristine MOs when the orbitals we hold cannot represent the
    // target protocol: a k change (projection needs the original-k source),
    // OR a TIGHTER thresh than the orbitals currently carry — re-truncating
    // an already-truncated function cannot restore the discarded precision,
    // so a thresh-only climb without the reload silently drags the coarse
    // protocol level's error into the fine protocol level (review io finding, verified).
    const bool need_pristine =
        (current_k_ != target_k) ||
        (current_thresh_ >= 0.0 && thresh < current_thresh_);
    if (need_pristine) {
        // Reload pristine MOs at original_k_ from the archive, then project to
        // target. GroundState is only built via from_archive, so the
        // checkpoint to reload from always exists.
        load_orbitals(world);
        if (original_k_ != target_k) {
            reconstruct(world, scf_->amo);
            for (auto& orbital : scf_->amo) {
                orbital = project(orbital, target_k, thresh, true);
            }

            if (!is_spin_restricted()) {
                reconstruct(world, scf_->bmo);
                for (auto& orbital : scf_->bmo) {
                    orbital = project(orbital, target_k, thresh, true);
                }
            }
        }
        truncate(world, scf_->amo, thresh);
        if (!is_spin_restricted()) {
            truncate(world, scf_->bmo, thresh);
        }
        current_k_ = target_k;
    } else {
        truncate(world, scf_->amo, thresh);
        if (!is_spin_restricted()) {
            truncate(world, scf_->bmo, thresh);
        }
    }
    current_thresh_ = thresh;

    // Build QProjectors from current orbitals
    q_alpha_ = QProjector<double, 3>(scf_->get_amo());
    if (!is_spin_restricted()) {
        q_beta_ = QProjector<double, 3>(scf_->get_bmo());
    }

    // Initialize SCF's internal state for the current protocol.
    // set_protocol sets FunctionDefaults (k, thresh, cubic_cell),
    // vtol (used by apply_potential for mul_sparse), coulop, gradop, mask.
    // Without this, apply_potential and make_fock_matrix produce wrong results
    // because vtol is uninitialized and the box boundaries may be wrong.
    scf_->set_protocol<3>(world, thresh);

    // Build V_local for the response solver (multiplicative potential)
    build_v_local(world, vtol, coulop);

    // Build Fock matrices using SCF's own methods
    build_fock_matrices(world, vtol, fock_json_file, verbose);

    prepared_ = true;

    if (verbose && world.rank() == 0) {   // F2d-ii: suppressed in subworlds
        print_info();
    }
}

void GroundState::build_v_local(World& world, double vtol,
                                 const poperatorT& coulop) {
    // Density: alpha + beta (for restricted, brho = arho so total = 2*arho)
    auto arho = scf_->make_density(world, scf_->aocc, scf_->amo);
    functionT rho;
    if (is_spin_restricted()) {
        rho = 2.0 * arho;
    } else {
        auto brho = scf_->make_density(world, scf_->bocc, scf_->bmo);
        rho = arho + brho;
    }

    // Nuclear potential
    scf_->make_nuclear_potential(world);
    world.gop.fence();
    auto vnuc = scf_->potentialmanager->vnuclear();
    vnuc.truncate(vtol);

    // Coulomb potential from total density
    auto vcoul = apply(*coulop, rho);
    vcoul.truncate(vtol);
    rho.clear();

    // Assemble V_local = V_nuc + V_coul
    v_local_ = vnuc + vcoul;
    vnuc.clear();
    vcoul.clear();

    // Add XC potential if DFT (not pure HF)
    if (scf_->xc.is_dft() && scf_->xc.hf_exchange_coefficient() != 1.0) {
        XCOperator<double, 3> xc_op(world, scf_->param.xc(),
                                     is_spin_restricted(),
                                     arho, arho, scf_->param.dft_deriv());
        v_local_ += xc_op.make_xc_potential();
    }
    arho.clear();
}

void GroundState::build_fock_matrices(World& world, double vtol,
                                       const std::string& fock_json_file, bool verbose) {
    auto thresh = FunctionDefaults<3>::get_thresh();
    auto current_k = FunctionDefaults<3>::get_k();

    // Read the saved matrices only at the level they were saved at: for a
    // node, its description's thresh and k, compared as numbers. Otherwise
    // build them from the orbitals. One line says which.
    const auto protocol_key = fock_level_name(thresh, current_k);
    bool loaded_from_file = false;
    std::string reason = "no Fock file given";
    if (!fock_json_file.empty() && std::filesystem::exists(fock_json_file)) {
        auto fock_json = broadcast_json_file(world, fock_json_file);
        world.gop.fence();

        const auto choice = choose_saved_fock(fock_json, fock_level_, thresh, current_k);
        reason = choice.reason;
        if (!choice.entry.empty()) {
            const auto& entry = fock_json[choice.entry];
            focka_ = tensor_from_json<double>(entry["focka"]);
            if (!is_spin_restricted() && entry.contains("fockb")) {
                fockb_ = tensor_from_json<double>(entry["fockb"]);
            } else {
                fockb_ = copy(focka_);
            }
            loaded_from_file = focka_.ndim() == 2 && focka_.dim(0) == static_cast<long>(scf_->amo.size());
            if (!loaded_from_file) reason = "the saved matrix does not match the orbital count";
        }
    } else if (!fock_json_file.empty()) {
        reason = "no Fock file saved";
    }
    if (verbose && world.rank() == 0) {
        if (loaded_from_file)
            print("Ground-state Fock matrix: read from", fock_json_file, "(" + protocol_key + ")");
        else
            print("Ground-state Fock matrix: rebuilt from the orbitals (" + protocol_key + "):", reason);
    }

    if (!loaded_from_file) {
        // Build Fock matrices using SCF's own pipeline:
        //   1. apply_potential: builds V_eff*phi (V_local + V_xc + K)
        //   2. make_fock_matrix: T + <phi|V_eff|phi>, symmetrized

        // SCF::apply_potential needs vlocal = V_nuc + V_coul (without V_xc;
        // apply_potential adds V_xc and K internally).
        // Rebuild the bare vlocal for SCF's interface.
        auto arho = scf_->make_density(world, scf_->aocc, scf_->amo);
        functionT rho;
        if (is_spin_restricted()) {
            rho = 2.0 * arho;
        } else {
            auto brho = scf_->make_density(world, scf_->bocc, scf_->bmo);
            rho = arho + brho;
        }
        arho.clear();

        scf_->make_nuclear_potential(world);
        world.gop.fence();
        auto vnuc = scf_->potentialmanager->vnuclear();
        vnuc.truncate(vtol);

        // coulop already set by set_protocol in prepare()
        auto vcoul = apply(*scf_->coulop, rho);
        vcoul.truncate(vtol);
        rho.clear();

        functionT vlocal_bare = vnuc + vcoul;
        vnuc.clear();
        vcoul.clear();

        // Alpha Fock matrix
        double exca = 0.0, enla = 0.0, ekina = 0.0;
        auto Vpsia = scf_->apply_potential(
            world, scf_->aocc, scf_->amo, vlocal_bare, exca, enla, 0);
        focka_ = scf_->make_fock_matrix(
            world, scf_->amo, Vpsia, scf_->aocc, ekina);
        Vpsia.clear();

        // Beta Fock matrix
        if (!is_spin_restricted() && num_beta() > 0) {
            double excb = 0.0, enlb = 0.0, ekinb = 0.0;
            auto Vpsib = scf_->apply_potential(
                world, scf_->bocc, scf_->bmo, vlocal_bare, excb, enlb, 1);
            fockb_ = scf_->make_fock_matrix(
                world, scf_->bmo, Vpsib, scf_->bocc, ekinb);
            Vpsib.clear();
        } else {
            fockb_ = copy(focka_);
        }
    }

    // Build off-diagonal versions (zero the diagonal)
    focka_no_diag_ = copy(focka_);
    for (long i = 0; i < num_alpha(); i++) {
        focka_no_diag_(i, i) = 0.0;
    }

    fockb_no_diag_ = copy(fockb_);
    for (long i = 0; i < static_cast<long>(fockb_.dim(0)); i++) {
        fockb_no_diag_(i, i) = 0.0;
    }
}

// ---------------------------------------------------------------------------
// Cached operator accessors
// ---------------------------------------------------------------------------

const real_function_3d& GroundState::V_local() const {
    MADNESS_CHECK(prepared_);
    return v_local_;
}

const tensorT& GroundState::focka() const {
    MADNESS_CHECK(prepared_);
    return focka_;
}

const tensorT& GroundState::fockb() const {
    MADNESS_CHECK(prepared_);
    return fockb_;
}

const tensorT& GroundState::focka_no_diag() const {
    MADNESS_CHECK(prepared_);
    return focka_no_diag_;
}

const tensorT& GroundState::fockb_no_diag() const {
    MADNESS_CHECK(prepared_);
    return fockb_no_diag_;
}

const QProjector<double, 3>& GroundState::Q() const {
    MADNESS_CHECK(prepared_);
    return q_alpha_;
}

const QProjector<double, 3>& GroundState::Q_alpha() const {
    MADNESS_CHECK(prepared_);
    return q_alpha_;
}

const QProjector<double, 3>& GroundState::Q_beta() const {
    MADNESS_CHECK(prepared_);
    return q_beta_;
}

// ---------------------------------------------------------------------------
// Info
// ---------------------------------------------------------------------------

void GroundState::print_info() const {
    print("GROUND_STATE_INFO (v3)");
    print("  xc =", scf_->param.xc());
    print("  spin_restricted =", is_spin_restricted());
    print("  num_alpha =", num_alpha());
    if (!is_spin_restricted()) {
        print("  num_beta =", num_beta());
    }
    print("  box_l =", L());
    print("  k =", k());
    print("  orbital_energies_alpha =", scf_->aeps);
    if (!is_spin_restricted() && scf_->beps.size() > 0) {
        print("  orbital_energies_beta =", scf_->beps);
    }
    if (prepared_) {
        print("  focka shape =", focka_.dim(0), "x", focka_.dim(1));
        if (!is_spin_restricted()) {
            print("  fockb shape =", fockb_.dim(0), "x", fockb_.dim(1));
        }
    }
    print("  prepared =", prepared_);
    print("------------------------------------------------------------");
}

} // namespace molresponse_v3
