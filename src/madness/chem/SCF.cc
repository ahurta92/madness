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

/// \file SCF.cc
/// \brief Molecular HF and DFT code
/// \defgroup moldft The molecular density functional and Hartree-Fock code



#include <madness/chem/DensityChanges.h>
#include <madness/chem/IterationOutput.h>
#include <madness/chem/ExplicitCriteria.h>
#include <madness/chem/FunctionMetricSummary.h>
#include <madness/chem/FunctionResidualReport.h>
#include "funcdefaults.h"
#include "tensor_json.hpp"
#include <madness/world/worldmem.h>
#include <madness/world/ranks_and_hosts.h>
#include <madness.h>
#include <madness/chem/SCF.h>
#include <madness/chem/SCFEvaluationPolicy.h>
#include <madness/chem/MetricHelpers.h>
#include <limits>
#include <madness/chem/KineticEnergy.h>
#include <madness/chem/Restart.h>
#include <madness/chem/RootCoordination.h>
#include <madness/chem/population.h>
#include <madness/chem/RunFiles.h>
#include <set>
#include <madchem.h>

#if defined(__has_include)
#  if __has_include(<filesystem>)
#    define MADCHEM_HAS_STD_FILESYSTEM
// <filesystem> is not reliably usable on Linux with gcc < 9
#    if defined(__GNUC__)
#      if __GNUC__ >= 7 && __GNUC__ < 9
#        undef MADCHEM_HAS_STD_FILESYSTEM
#      endif
#    endif
#    if defined(MADCHEM_HAS_STD_FILESYSTEM)

#      include <filesystem>

#    endif
#  endif
#endif

using namespace madchem;
namespace madness {

//    // moved to vmra.h
//    template <typename T, std::size_t NDIM>
//    DistributedMatrix<T> matrix_inner(const DistributedMatrixDistribution& d,
//                                      const std::vector< Function<T,NDIM> >& f,
//                                      const std::vector< Function<T,NDIM> >& g,
//                                      bool sym=false)


template<typename T, std::size_t NDIM>
static void verify_tree(World& world, const std::vector<Function<T, NDIM> >& v) {
    for (unsigned int i = 0; i < v.size(); i++) {
        v[i].verify_tree();
    }
}

template<int NDIM>
struct unaryexp {
    void operator()(const Key<NDIM>& key, Tensor<double_complex>& t) const {
        //vzExp(t.size, t.ptr(), t.ptr());
        UNARY_OPTIMIZED_ITERATOR(double_complex, t, *_p0 = exp(*_p0););
    }

    template<typename Archive>
    void serialize(Archive& ar) {}
};


static double rsquared(const coordT& r) {
    return r[0] * r[0] + r[1] * r[1] + r[2] * r[2];
}

// // Returns exp(-I*t*V)
// static Function<double_complex, 3> make_exp(double t, const Function<double, 3>& v) {
//     v.reconstruct();
//     Function<double_complex, 3> expV = double_complex(0.0, -t) * v;
//     expV.unaryop(unaryexp<3>());
//     //expV.truncate(); expV.reconstruct();
//     return expV;
// }

// Timer modified to correctly nest
static bool print_timings = false;
static std::vector<double> ttt, sss;

static void START_TIMER(World& world) {
    world.gop.fence();
    ttt.push_back(wall_time());
    sss.push_back(cpu_time());
}

static double pop(std::vector<double>& v) {
    MADNESS_ASSERT(v.size());
    double x = v.back();
    v.pop_back();
    return x;
}

static void END_TIMER(World& world, const char *msg) {
    double wall = wall_time() - pop(ttt), cpu = cpu_time() - pop(sss);
    if (world.rank() == 0 and print_timings) printf("timer: %20.20s %8.2fs %8.2fs\n", msg, cpu, wall);
}


/// Given overlap matrix, return rotation with 3rd order error to orthonormalize the vectors
tensorT Q3(const tensorT& s) {
    tensorT Q = inner(s, s);
    Q.gaxpy(0.2, s, -2.0 / 3.0);
    for (int i = 0; i < s.dim(0); ++i) Q(i, i) += 1.0;
    return Q.scale(15.0 / 8.0);
}

/// Given overlap matrix, return rotation with 2nd order error to orthonormalize the vectors
tensorT Q2(const tensorT& s) {
    tensorT Q = -0.5 * s;
    for (int i = 0; i < s.dim(0); ++i) Q(i, i) += 1.5;
    return Q;
}

void SCF::output_scf_info_schema(const std::map<std::string, double> &vals,
                                 const tensorT &dipole_T) const {
    nlohmann::json j = {};
    // if it exists figure out the size.  pushback for each protocol
    const double thresh = FunctionDefaults<3>::get_thresh();
    const int k = FunctionDefaults<3>::get_k();
    j["scf_threshold"] = thresh;
    j["scf_k"] = k;
    for (auto const &[key, val]: vals) {
        j[key] = val;
    }
    j["scf_dipole_moment"] = tensor_to_json(dipole_T);
    update_schema(param.prefix()+".scf_info", j);
}

void SCF::output_calc_info_schema() const {
    nlohmann::json j = {};
        vec_pair_ints int_vals;
        vec_pair_T<double> double_vals;
        vec_pair_tensor_T<double> double_tensor_vals;


        int_vals.emplace_back("calcinfo_nmo", param.nmo_alpha() + param.nmo_beta());
        int_vals.emplace_back("calcinfo_nalpha", param.nalpha());
        int_vals.emplace_back("calcinfo_nbeta", param.nbeta());
        int_vals.emplace_back("calcinfo_natom", molecule.natom());
        int_vals.emplace_back("k", FunctionDefaults<3>::get_k());

        to_json(j, int_vals);
        //    double_vals.push_back({"return_energy", value(molecule.get_all_coords().flat())});
        double_vals.emplace_back("return_energy", current_energy);
        to_json(j, double_vals);
        double_tensor_vals.emplace_back("scf_eigenvalues_a", aeps);
        if (param.nbeta() != 0 && !param.spin_restricted()) {
            double_tensor_vals.emplace_back("scf_eigenvalues_b", beps);
        }

        to_json(j, double_tensor_vals);
        param.to_json(j);
        j["molecule"]= molecule.to_json();
        e_data.to_json(j);

        //    output_schema(param.prefix()+".calc_info", j);
        update_schema(param.prefix()+".calc_info", j);
}

void scf_data::add_data(std::map<std::string, double> values) {
    //print("ADDING DATA");

    iter++;
    std::for_each(e_data.begin(), e_data.end(), [&values](auto &v) {
    //    print(v.first, " : ", values[v.first]);
        v.second.push_back(values[v.first]);
    });
}

scf_data::scf_data() : iter(0) {

    e_data.insert({"e_kinetic", std::vector<double>(0)});
    e_data.insert({"e_local", std::vector<double>(0)});
    e_data.insert({"e_nuclear", std::vector<double>(0)});
    e_data.insert({"e_coulomb", std::vector<double>(0)});
    e_data.insert({"e_pcm", std::vector<double>(0)});
    e_data.insert({"e_disp", std::vector<double>(0)});
    e_data.insert({"e_xc", std::vector<double>(0)});
    e_data.insert({"e_nrep", std::vector<double>(0)});
    e_data.insert({"e_tot", std::vector<double>(0)});
}


std::map<std::string, double> scf_data::final_values() const {
    std::map<std::string, double> values;
    for (const auto& [key, rows] : e_data)
        if (!rows.empty()) values[key] = rows.back();
    return values;
}

void scf_data::to_json(json &j) const {
    madness::print("SCF DATA TO JSON");

    j["scf_e_data"] = json();
    j["scf_e_data"]["iterations"] = iter;
    j["scf_e_data"]["data"] = {};

    for (const auto &e: e_data) {
        //::print(e.second);
        j["scf_e_data"]["data"][e.first]= e.second;
    }
}

void scf_data::print_data() {
    for (const auto &[key, value]: e_data) { print(key, " : ", value); }
}

void scf_data::add_gradient(const Tensor<double> &grad) {
    gradient = tensor_to_json(grad);
}

SCF::SCF(World& world, const CalculationParameters& param1, const Molecule& molecule,
         const PCMParameters& pcm_param1)
    : molecule(molecule), param(param1), pcm_param(pcm_param1) {
    PROFILE_MEMBER_FUNC(SCF);

    if (world.rank() == 0) {
        if (this->param.get<bool>("psp_calc")) {
            this->molecule.parameters.set_user_defined_value("psp_calc", true);
        }
        const std::string gth_file = CalculationParameters::select_gth_file(
            this->param.xc(), this->molecule.parameters.psp_file());
        this->molecule.update_pseudo_atom_charges(gth_file);
        if (!this->molecule.parameters.pure_ae()) {
            this->molecule.parameters.set_user_defined_value("psp_file", gth_file);
        }
        //account for nwchem aobasis generation
        if (param.nwfile() == "none") reset_aobasis(param.aobasis());
        else aobasis.read_nw_file(param.nwfile());
        this->param.set_derived_values(this->molecule);
    }
    world.gop.broadcast_serializable(this->molecule, 0);
    world.gop.broadcast_serializable(param, 0);
    world.gop.broadcast_serializable(aobasis, 0);

    // after the broadcast, so every rank derives the solvent from the same pcm_data;
    // pure computation, so no second broadcast is needed
    this->pcm_param.set_derived_values(param);

    if (param.print_level() > 2) print_timings = true;

    xc.initialize(param.xc(), !param.spin_restricted(), world, param.print_level() >= 10);
    //xc.plot();

    // Constructed here, next to the functional it belongs to, and not lazily at
    // the first energy evaluation: an unusable functional name for the D3
    // parameter tables must abort before any work is done, and the ctor throws
    // collectively (every rank runs it, none of it touches MPI).
    dispersion = DispersionCorrection(param.dispersion(), param.xc(),
                                      param.dispersion_functional(),
                                      param.dispersion_atm());

    // Ensure we have enough basis functions to guess the requested
    // number of states ... a minimal basis for a closed-shell atom
    // might not have any functions for virtuals.
    int nbf = aobasis.nbf(molecule);
    if ((this->param.nmo_alpha()>nbf) or (this->param.nmo_beta()>nbf)) error("too few basis functions?", nbf);

    FunctionDefaults<3>::set_cubic_cell(-param.L(), param.L());
    //set_protocol < 3 > (world, param.econv());
    FunctionDefaults<3>::set_truncate_mode(1);
    FunctionDefaults<3>::set_debug(param.print_level() >= 10);

}

void SCF::set_print_timings(const bool value) {
    print_timings=value;
}

void SCF::copy_data(World& world, const SCF& other) {
    aeps = copy(other.aeps);
    beps = copy(other.beps);
    aocc = copy(other.aocc);
    bocc = copy(other.bocc);
    amo = copy(world, other.amo);
    bmo = copy(world, other.bmo);
    aset = other.aset;
    bset = other.bset;
    ao = copy(world, other.ao);
    at_to_bf = other.at_to_bf;
    at_nbf = other.at_nbf;
}

RestartMetadata SCF::orbital_metadata() const {
    // The header layout lives in RestartMetadata (chem/Restart.h) -- do not
    // open-code it here. Adding a field there is enough; this call and
    // load_mos() below both follow.
    RestartMetadata meta;
    meta.current_energy = current_energy;
    meta.spin_restricted = param.spin_restricted();
    meta.L = param.L();
    meta.k = FunctionDefaults<3>::get_k();
    meta.molecule = molecule;
    meta.xc = param.xc();
    meta.localize = param.localize_method();
    meta.converged_for_thresh = converged_for_thresh;
    meta.converged_for_dconv = converged_for_dconv;
    meta.representation = restart_representation;
    meta.ncf = restart_ncf;
    meta.eprec = molecule.parameters.eprec();
    meta.madness_version = MADNESS_PACKAGE_VERSION;
    return meta;
}

std::string SCF::write_mos(World& world, const std::string& basename,
                           const RestartMetadata& meta) const {
    archive::ParallelOutputArchive<> ar(world, native_archive_name(basename), param.get<int>("nio"));
    meta.write(ar);
    ar & static_cast<unsigned int>(amo.size());
    ar & aeps & aocc & aset;
    for (const auto& orbital : amo) ar & orbital;
    if (!param.spin_restricted()) {
        ar & static_cast<unsigned int>(bmo.size());
        ar & beps & bocc & bset;
        for (const auto& orbital : bmo) ar & orbital;
    }
    return saved_state::close_archive(ar);
}

void SCF::save_mos(World& world) {
    PROFILE_MEMBER_FUNC(SCF);
    const auto error = write_mos(world, param.prefix()+".restartdata", orbital_metadata());
    // The legacy writer also checks buffered write failures before proceeding.
    saved_state::detail::collective_error(world, error);

    // Do not make a restartaodata file if nwchem orbitals used,
    // as no aoamo/aobmo overlap matrix can be computed
    if (param.nwfile() == "none") {
        tensorT Saoamo = matrix_inner(world, ao, amo);
        // no beta orbitals (nbeta == 0): matrix_inner refuses an empty vector, and load_mos expects ao.size() x 0
        tensorT Saobmo = param.spin_restricted() ? tensorT()
                       : bmo.empty()             ? tensorT(long(ao.size()), 0l)
                                                 : matrix_inner(world, ao, bmo);
        if (world.rank() == 0) {
            archive::BinaryFstreamOutputArchive arao(param.prefix()+".restartaodata");
            arao << Saoamo << aeps << aocc << aset;
            if (!param.spin_restricted()) arao << Saobmo << beps << bocc << bset;
        }
    }
}

void SCF::load_mos(World& world, const bool allow_fewer) {
    last_load_padded = false;
    PROFILE_MEMBER_FUNC(SCF);
    //        const double trantol = vtol / std::min(30.0, double(param.nalpha));

    bool needs_redo=false; // if we need to redo the orbitals, e.g. because of a change in k or thresh

    amo.clear();
    bmo.clear();

    archive::ParallelInputArchive<archive::BinaryFstreamInputArchive> ar(world, native_archive_name(param.prefix()+".restartdata"));

    // The header, then one block of orbitals per spin. RestartMetadata::read
    // accepts version 4 and 5, so archives written before the header carried a
    // representation tag or converged_for_dconv still load; the fields they lack
    // come back as "unknown"/1e10 rather than as a claim the archive never made.
    RestartMetadata meta;
    meta.read(ar);

    // NOTE: xc and localize are deliberately NOT copied back into param. The old
    // code appeared to do so with `ar & param.xc()`, but those getters return by
    // value and the input operator& takes const T&, so every one of those reads
    // landed in a temporary and was discarded. Making it look intentional here
    // rather than reviving a behaviour nobody has depended on.
    if (not meta.representation_matches(restart_representation)) {
        // Print before throwing: MadnessException keeps the char* it is handed
        // without copying (world/madness_exception.h), so a c_str() from a local
        // string dangles by the time anything prints it -- the message comes out
        // empty. The detail is the whole value of this check, so emit it here.
        if (world.rank() == 0) {
            print("ERROR: restartdata holds '"+madness::to_string(meta.representation)+
                  "' functions, but this calculation wants '"+madness::to_string(restart_representation)+
                  "'. moldft orbitals (psi) and nemo orbitals (F = psi/R) are not");
            print("interchangeable; point the run at the right archive, or set a");
            print("different prefix so the two engines stop sharing a filename.");
        }
        MADNESS_EXCEPTION("restartdata representation does not match this calculation", 1);
    }

    // more basic checks. Print before throwing: MadnessException stores the bare
    // `const char*` without copying it (madness_exception.h), so a c_str() from a
    // local std::string dangles and the message comes out empty -- which is what
    // this check did until now.
    if (meta.L!=param.L()) {
        if (world.rank() == 0)
            print("inconsistent box size in restartdata file:", meta.L,
                  "vs. input parameter:", param.L());
        MADNESS_EXCEPTION("inconsistent box size in restartdata file", 1);
    }

    // compare_geometry, not Molecule::operator==: the latter also compares rcut
    // and the whole MolecularParameters object, including each parameter's
    // precedence, so a deserialized molecule differs from a freshly parsed one
    // even when every atom sits at the same place -- and this warning fired on
    // every restart. What matters here is the atoms, in order.
    const Molecule& mol = meta.molecule;
    if (compare_geometry(mol, molecule) != GeometryMatch::same) {
        if (world.rank() == 0) {
            print("Warning: molecule in archive does not match the requested molecule");
            print("using the orbitals as a guess for the requested geometry; the");
            print("geometry stored in the archive was");
            mol.print();
        }
    }

    auto check_and_set_thresh = [&world, &needs_redo](std::vector<real_function_3d>& mo) {
        if (mo[0].thresh() *0.999 > FunctionDefaults<3>::get_thresh()) {
            if (world.rank() == 0) print("Warning: thresh in archive does not match the current thresh: ",
                                         mo[0].thresh(), " vs. ", FunctionDefaults<3>::get_thresh());
            set_thresh(world, mo, FunctionDefaults<3>::get_thresh());
            needs_redo=true;
        }
    };

    auto check_and_project_k = [&world, &needs_redo](std::vector<real_function_3d>& mo) {
        auto k=FunctionDefaults<3>::get_k();
        if (mo[0].k() != k) {
            if (world.rank() == 0) print("Warning: k in archive does not match the current k");
            for (unsigned int i = 0; i < mo.size(); ++i)
                mo[i] = madness::project(mo[i], k, FunctionDefaults<3>::get_thresh(), false);
            needs_redo=true;
        }
    };


    // load orbitals
    MolecularOrbitals<double,3> amos, bmos;
    amos.load_mos(ar, molecule, param.nmo_alpha(), allow_fewer);
    amo= amos.get_mos();
    aocc=amos.get_occ();
    aeps=amos.get_eps();
    aset=amos.get_localize_sets();
    if (world.rank()==0) {
        print("loaded ", amo.size(), " alpha MOs from restartdata with thresh and k: ",amo[0].thresh(), amo[0].k());
    }

    check_and_project_k(amo);
    check_and_set_thresh(amo);

    if (param.have_beta()) {
        bmos.load_mos(ar, molecule, param.nmo_beta(), allow_fewer);
        bmo= bmos.get_mos();
        bocc=bmos.get_occ();
        beps=bmos.get_eps();
        bset=bmos.get_localize_sets();
        check_and_project_k(bmo);
        check_and_set_thresh(bmo);
    }

    // virtuals the archive lacks start from the atomic guess, so the stored
    // convergence claim no longer describes what we hold; the energy still does,
    // it belongs to the occupied orbitals alone
    const bool padded = pad_virtuals_from_guess(world);
    last_load_padded = padded;

    // if everything worked out, set convergence parameters
    if (needs_redo) {
        // reprojected in k or re-truncated, so the stored convergence no longer
        // describes the orbitals we now hold
        converged_for_thresh=1.e10;
        converged_for_dconv=1.e10;
        current_energy=1.e10;
    } else {
        converged_for_thresh= padded ? 1.e10 : meta.converged_for_thresh;
        converged_for_dconv= padded ? 1.e10 : meta.converged_for_dconv;
        current_energy=meta.current_energy;
    }
    // NB: the requested geometry wins. Restarting must never silently move the
    // molecule to the one stored in the archive -- during a geometry
    // optimization that would compute the energy at a geometry the optimizer
    // did not ask for.
}


/// get the initial orbitals for a calculation, from the source the plan names

/// The precedence ladder that used to live here is gone: which source to use is
/// decided once, up front, by plan_restart() (RestartPlan.h), from the archive's
/// header rather than from file existence plus a handful of booleans. All this
/// does is carry the decision out.
///
/// The one thing that cannot be decided from a header is whether the orbitals
/// themselves load. If they do not, an automatic plan falls back to the initial
/// guess -- loudly, since a header that parsed and a body that did not is a
/// damaged archive -- while an explicitly requested source throws, because a
/// silent fresh start is exactly what someone asking to resume a long run does
/// not want.
void SCF::get_initial_orbitals(World& world, RestartPlan& plan) {

    if (plan.iterate) {
        converged_for_thresh = 1.e10;
        converged_for_dconv = 1.e10;
        current_energy = 1.e10;
    }

    auto from_initial_guess=[&](World& world) {
        if (world.rank()==0) print("starting from the atomic initial guess");
        reset_aobasis(param.aobasis());
        ao = project_ao_basis(world, aobasis);
        make_nuclear_potential(world);
        initial_guess(world);
    };

    auto load_from=[&](World& world, const RestartSource source) {
        if (world.rank()==0) print("reading initial orbitals from "+madness::to_string(source));
        if (source==RestartSource::restartdata) {
            // pad a short archive only when the run iterates
            load_mos(world, plan.iterate);
            // load_mos reads nmo_alpha orbitals (occupied + virtuals), so this
            // must compare against nmo_alpha -- comparing against nalpha made
            // every restart with nvalpha>0 throw.
            MADNESS_CHECK_THROW(amo.size()==size_t(param.nmo_alpha()),"inconsistent restart data");

        } else if (source==RestartSource::restartao) {
            reset_aobasis("sto-3g");
            ao = project_ao_basis(world, aobasis);
            if (not restart_aos(world))
                MADNESS_EXCEPTION("could not read the AO projections from restartaodata",1);

        } else if (source==RestartSource::nwchem) {
            initial_guess_from_nwchem(world);   // throws if it does not work

        } else {
            MADNESS_EXCEPTION("unhandled restart source",1);
        }
    };

    if (not plan.needs_load()) {
        from_initial_guess(world);
        return;
    }

    if (plan.mode!=RestartMode::automatic) {
        load_from(world,plan.source);        // no fallback: the user was explicit
        return;
    }

    std::string errmsg;
    int loaded=1;
    try {
        load_from(world,plan.source);
    } catch (const std::exception& e) {
        loaded=0;
        errmsg=(e.what()!=nullptr) ? e.what() : "no message";
    }

    // Agree across ranks before doing anything else. A rank that loaded while
    // another fell back would build a different set of Functions from here on and
    // the two would diverge on the next collective -- a hang, which is worse than
    // a wrong answer because it leaves nothing to debug. This cannot rescue a
    // failure that happened *inside* a collective (the ranks are already out of
    // step by then), but it does keep an asymmetric read failure from spreading.
    world.gop.min(loaded);

    if (loaded==0) {
        if (world.rank()==0) {
            print("WARNING: could not read the initial orbitals from",
                  madness::to_string(plan.source));
            if (not errmsg.empty()) print("WARNING:", errmsg);
            print("WARNING: falling back to the atomic initial guess. If this archive"
                  " should be readable, that is a bug or a damaged file.");
        }
        // The plan was built on the assumption that those orbitals would load. They
        // did not, so the protocol levels it wanted to skip are not covered by anything: an
        // atomic guess dropped straight onto the finest protocol level is both wasteful and a
        // poor starting point. Start over at protocol level 0.
        plan.source=RestartSource::initial_guess;
        plan.iterate=true;
        plan.protocol_start=0;
        // and put FunctionDefaults back on protocol level 0 before building the guess, so the
        // orbitals and k agree: the caller set the protocol to the protocol level the plan
        // wanted to resume at, and nothing reprojects the first protocol level it runs.
        set_protocol<3>(world,param.protocol()[0]);
        from_initial_guess(world);
    }
}


void SCF::do_plots(World& world) {
    PROFILE_MEMBER_FUNC(SCF);
    START_TIMER(world);

    std::vector<long> npt(3, static_cast<long>(param.get<int>("npt_plot")));
    const bool cube      = param.get<bool>("plotcube");
    const int  npt_cube  = param.get<int>("npt_plot");
    const auto cube_hdr  = molecule.cubefile_header();

    // plot_cell() returns a COPY (empty when the knob is unset). Assigning to
    // it would modify a discarded temporary, leaving plotdx with an empty cell
    // and a null-pointer deref (mraimpl.h plotdx, cell(d,0)). Build a local
    // cell and pass it to every plot below.
    Tensor<double> cell = param.plot_cell();
    if (cell.size() == 0)
        cell = copy(FunctionDefaults<3>::get_cell());

    if (param.get<bool>("plotdens") || param.get<bool>("plotcoul")) {
        functionT rho;
        rho = make_density(world, aocc, amo);

        if (param.spin_restricted()) {
            rho.scale(2.0);
        } else {
            functionT rhob = make_density(world, bocc, bmo);
            functionT rho_spin = rho - rhob;
            rho += rhob;
            plotdx(rho_spin, "spin_density.dx", cell, npt, true);
            if (cube) plot_cubefile<3>(world, rho_spin, "spin_density.cube", cube_hdr, npt_cube);

        }
        plotdx(rho, "total_density.dx", cell, npt, true);
        if (cube) plot_cubefile<3>(world, rho, "total_density.cube", cube_hdr, npt_cube);
        if (param.get<bool>("plotcoul")) {
            real_function_3d vnuc = potentialmanager->vnuclear();
            functionT vlocl = vnuc + apply(*coulop, rho);
            vlocl.truncate();
            vlocl.reconstruct();
            plotdx(vlocl, "coulomb.dx", cell, npt, true);
            if (cube) plot_cubefile<3>(world, vlocl, "coulomb.cube", cube_hdr, npt_cube);
        }
    }

    for (int i = param.get<int>("plotlo"); i <= param.get<int>("plothi"); ++i) {
        const std::size_t bufsize=256;
        char fname[bufsize];
        if (i < param.nalpha()) {
            snprintf(fname,bufsize, "amo-%5.5d.dx", i);
            plotdx(amo[i], fname, cell, npt, true);
            if (cube) {
                snprintf(fname,bufsize, "amo-%5.5d.cube", i);
                plot_cubefile<3>(world, amo[i], fname, cube_hdr, npt_cube);
            }
        }
        if (!param.spin_restricted() && i < param.nbeta()) {
            snprintf(fname,bufsize, "bmo-%5.5d.dx", i);
            plotdx(bmo[i], fname, cell, npt, true);
            if (cube) {
                snprintf(fname,bufsize, "bmo-%5.5d.cube", i);
                plot_cubefile<3>(world, bmo[i], fname, cube_hdr, npt_cube);
            }
        }
    }
    END_TIMER(world, "plotting");
}

void SCF::project(World& world) {
    PROFILE_MEMBER_FUNC(SCF);
    reconstruct(world, amo);
    for (unsigned int i = 0; i < amo.size(); ++i) {
        amo[i] = madness::project(amo[i], FunctionDefaults<3>::get_k(),
                                  FunctionDefaults<3>::get_thresh(), false);
    }
    world.gop.fence();
    truncate(world, amo);
    normalize(world, amo);
    if (param.nbeta() && !param.spin_restricted()) {
        reconstruct(world, bmo);
        for (unsigned int i = 0; i < bmo.size(); ++i) {
            bmo[i] = madness::project(bmo[i], FunctionDefaults<3>::get_k(),
                                      FunctionDefaults<3>::get_thresh(), false);
        }
        world.gop.fence();
        truncate(world, bmo);
        normalize(world, bmo);
    }
}

namespace {
// Say which GTH data file the run reads and what it was fitted for, and
// record both for results.json. One line, and at most one warning, per file
// and functional in a launch (the potential is rebuilt at each protocol level).
void note_pseudopotential_file(World& world, const std::string& filename, const std::string& xc) {
    const std::string resolved = resolve_gth_filename(filename);
    const std::string fitted = gth_file_functional(resolved);
    madness::iteration::pseudopotential_provenance() = {
        {"pseudopotential_file", resolved},
        {"pseudopotential_functional", fitted.empty() ? std::string("not recorded") : fitted}};
    static std::set<std::string> noted;
    if (world.rank() != 0 || !noted.insert(resolved + '\n' + xc).second) return;
    const auto lower = [](std::string text) {
        for (auto& c : text) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
        return text;
    };
    std::cout << "GTH pseudopotential data: " << resolved << " (fitted for "
              << (fitted.empty() ? std::string("not recorded") : fitted) << ")" << std::endl;
    if (fitted.empty())
        std::cout << "Warning: " << resolved << " does not record the functional it was fitted for, so its match "
                  << "with this run's xc (" << xc << ") could not be checked; psp_file in the molecule block "
                  << "names the file" << std::endl;
    else if (lower(fitted) != lower(xc))
        std::cout << "Warning: the GTH data in " << resolved << " were fitted for " << fitted
                  << ", and this run's xc is " << xc << "; set psp_file in the molecule block to a file fitted for "
                  << xc << " if one exists" << std::endl;
}
} // namespace

void SCF::make_nuclear_potential(World& world) {
    PROFILE_MEMBER_FUNC(SCF);
    START_TIMER(world);
    potentialmanager = std::shared_ptr<PotentialManager
    >(new PotentialManager(molecule, molecule.parameters.core_type()));
    gthpseudopotential = std::shared_ptr<GTHPseudopotential<double>
    >(new GTHPseudopotential<double>(world, molecule));

    bool has_pseudo = false;
    bool has_ae = false;
    for (std::size_t i = 0; i < molecule.natom(); ++i) {
        if (molecule.get_pseudo_atom(i)) {
            has_pseudo = true;
        } else {
            has_ae = true;
        }
    }

    if (has_pseudo || (molecule.natom() == 0 && !molecule.parameters.pure_ae())) {
        const std::string gth_file = CalculationParameters::select_gth_file(
            param.xc(), molecule.parameters.psp_file());
        gthpseudopotential->make_pseudo_potential(world, gth_file);
        note_pseudopotential_file(world, gth_file, param.xc());
    }
    if (has_ae || (molecule.natom() == 0 && !molecule.parameters.psp_calc())) {
        potentialmanager->make_nuclear_potential(world);
    }
    END_TIMER(world, "Project vnuclear");
}

vecfuncT SCF::project_ao_basis(World& world, const AtomicBasisSet& aobasis) {
    PROFILE_MEMBER_FUNC(SCF);
    // Make at_to_bf, at_nbf ... map from atom to first bf on atom, and nbf/atom
    aobasis.atoms_to_bfn(molecule, at_to_bf, at_nbf);

    return SCF::project_ao_basis_only(world, aobasis, molecule);
}

vecfuncT SCF::project_ao_basis_only(World& world, const AtomicBasisSet& aobasis,
                                    const Molecule& molecule) {
    vecfuncT ao = vecfuncT(aobasis.nbf(molecule));
    for (int i = 0; i < aobasis.nbf(molecule); ++i) {
        functorT aofunc(new AtomicBasisFunctor(
                aobasis.get_atomic_basis_function(molecule, i)));
        ao[i] = factoryT(world).functor(aofunc).truncate_on_project().nofence().truncate_mode(1);
    }
    world.gop.fence();
    truncate(world, ao);
    normalize(world, ao);
    return ao;
}

void SCF::analyze_vectors(World& world, const vecfuncT& mo,
            const vecfuncT& ao, double vtol,
            const Molecule& molecule, const int print_level,
            const AtomicBasisSet& aobasis, const tensorT& occ,
            const tensorT& energy, const std::vector<int>& set) {
    START_TIMER(world);
    PROFILE_MEMBER_FUNC(SCF);
    tensorT Saomo = matrix_inner(world, ao, mo);
    tensorT Saoao = matrix_inner(world, ao, ao, true);
    int nmo1 = mo.size();
    tensorT rsq, dip(3, nmo1);
    {
        functionT frsq = factoryT(world).f(rsquared).initial_level(4);
        rsq = inner(world, mo, mul_sparse(world, frsq, mo, vtol));
        for (int axis = 0; axis < 3; ++axis) {
            functionT fdip = factoryT(world).functor(
                    functorT(new DipoleFunctor(axis))).initial_level(4);
            dip(axis, _) = inner(world, mo, mul_sparse(world, fdip, mo, vtol));
            for (int i = 0; i < nmo1; ++i)
                rsq(i) -= dip(axis, i) * dip(axis, i);

        }
    }
    tensorT C;
    END_TIMER(world, "Analyze vectors");

    START_TIMER(world);
    gesvp(world, Saoao, Saomo, C);
    END_TIMER(world, "Compute eigen gesv analyze vectors");
    C = transpose(C);
    long nmo = mo.size();
    size_t ncoeff = 0;
    for (long i = 0; i < nmo; ++i) {
        size_t ncoeffi = mo[i].size();
        ncoeff += ncoeffi;
        // if (world.rank() == 0 and (param.print_level() > 1)) {
        if (world.rank() == 0 and (print_level > 1)) {
            printf("  MO%4ld : ", i);
            if (set.size())
                printf("set=%d : ", set[i]);

            if (occ.size())
                printf("occ=%.2f : ", occ(i));

            if (energy.size())
                printf("energy=%13.8f : ", energy(i));

            printf("ncoeff=%.2e:", (double) ncoeffi);

            printf("center=(%.2f,%.2f,%.2f) : radius=%.2f\n", dip(0, i),
                   dip(1, i), dip(2, i), sqrt(rsq(i)));
            aobasis.print_anal(molecule, C(i, _));
            printf("total number of coefficients = %.8e\n\n", double(ncoeff));
        }
    }
}

// this version is faster than the previous version on BG/Q
distmatT SCF::kinetic_energy_matrix(World& world, const vecfuncT& v) const {
    PROFILE_MEMBER_FUNC(SCF);
    START_TIMER(world);
    reconstruct(world, v);
    END_TIMER(world, "KEmat reconstruct");
    // these operators serve only this matrix, which is the many-tree case the pool submission helps
    for (int axis = 0; axis < 3; ++axis) gradop[axis]->parallel_submit_ = true;
    START_TIMER(world);
    stage_halo(world, gradop, v);
    vecfuncT dvx = apply(world, *(gradop[0]), v, false);
    vecfuncT dvy = apply(world, *(gradop[1]), v, false);
    vecfuncT dvz = apply(world, *(gradop[2]), v, false);
    world.gop.fence();
    END_TIMER(world, "KEmat differentiate");
    // all three axes' halos are live until here, since all three are applied before the fence above
    clear_halo(v);
    START_TIMER(world);
    compress(world, dvx, false);
    compress(world, dvy, false);
    compress(world, dvz, false);
    world.gop.fence();
    END_TIMER(world, "KEmat compress");
    START_TIMER(world);
    auto r = kinetic_energy_matrix_from_gradients(world, {dvx, dvy, dvz});
    END_TIMER(world, "KEmat inner products");
    //tensorT p(v.size(),v.size());
    //r.copy_to_replicated(p);
    return r;
}

bool SCF::restart_aos(World& world) {
    tensorT Saoamo, Saobmo;
    bool OK = true;
    if (world.rank() == 0) {
        try {
            archive::BinaryFstreamInputArchive arao(param.prefix()+".restartaodata");
            arao >> Saoamo >> aeps >> aocc >> aset;
            if (Saoamo.dim(0) != int(ao.size()) || Saoamo.dim(1) != param.nmo_alpha()) {
                print(" AO alpha restart data size mismatch --- starting from atomic guess instead", Saoamo.dim(0),
                      ao.size(), Saoamo.dim(1), param.nmo_alpha());
                OK = false;
            }
            if (!param.spin_restricted()) {
                arao >> Saobmo >> beps >> bocc >> bset;
                if (Saobmo.dim(0) != int(ao.size()) || Saobmo.dim(1) != param.nmo_beta()) {
                    print(" AO beta restart data size mismatch --- starting from atomic guess instead", Saobmo.dim(0),
                          ao.size(), Saobmo.dim(1), param.nmo_beta());
                    OK = false;
                }
            }
            print("\nRestarting from AO projections on disk\n");
        }
        catch (...) {
            // Say so. This used to be silent (the print was commented out), which
            // made a wrong prefix or a truncated AO file indistinguishable from
            // "there was nothing to read".
            print("\nreading", param.prefix()+".restartaodata", "failed\n");
            OK = false;
        }
    }
    int fred = OK;
    world.gop.broadcast(fred, 0);
    OK = fred;
    if (!OK) return false;

    world.gop.broadcast_serializable(Saoamo, 0);
    if (!param.spin_restricted()) world.gop.broadcast_serializable(Saobmo, 0);

    tensorT S = matrix_inner(world, ao, ao), c;

    gesvp(world, S, Saoamo, c);
    amo = transform(world, ao, c, vtol, true);
    truncate(world, amo);
    orthonormalize(world, amo, param.nalpha());

    if (!param.spin_restricted()) {
        gesvp(world, S, Saobmo, c);
        bmo = transform(world, ao, c, vtol, true);
        truncate(world, bmo);
        orthonormalize(world, bmo, param.nbeta());
    }

    return true;
}


void SCF::initial_guess_from_nwchem(World& world) {
    START_TIMER(world);
    MADNESS_CHECK_THROW(param.nwfile()!="none","No NWChem file specified for initial guess");
    MADNESS_CHECK_THROW(amo.size()==0, "Initial guess already exists for amo");
    MADNESS_CHECK_THROW(bmo.size()==0, "Initial guess already exists for bmo");

    // Construct interface object from slymer namespace
    slymer::NWChem_Interface nwchem(param.nwfile(), std::cout);

    // For parallel runs, silencing all but 1 slymer instance
    // If print_level is too low, silence all
    if (world.rank() != 0 or param.print_level() < 4) {
        std::ostream dev_null(nullptr);
        nwchem.err = dev_null;
    }

    // Read in basis set
    nwchem.read(slymer::Properties::Basis);

    // Read in the molecular orbital coefficients, energies,
    // and occupancies
    nwchem.read(slymer::Properties::Energies | slymer::Properties::MOs | slymer::Properties::Occupancies);

    // Shift madness atoms to match nwchem atoms
    if (world.rank() == 0 && param.print_level() > 3)
        print("\nAligning atoms by moving MADNESS atoms to match NWChem atoms.");

    // Verify at least same number of atoms first
    MADNESS_ASSERT(nwchem.atoms.size() == size_t(molecule.natom()));

    // Get center of charge for nwchem
    std::vector<double> nw_coc(3, 0);
    double total_charge = 0.0;
    if (world.rank() == 0 && param.print_level() > 3) print("NWChem coordinates:");
    for (auto atom: nwchem.atoms) {
        int charge = symbol_to_atomic_number(atom.symbol);
        total_charge += charge;
        if (world.rank() == 0 && param.print_level() > 3)
            print(atom.symbol, atom.position[0], atom.position[1], atom.position[2]);
        nw_coc[0] += atom.position[0] * charge;
        nw_coc[1] += atom.position[1] * charge;
        nw_coc[2] += atom.position[2] * charge;
    }
    nw_coc[0] = nw_coc[0] / total_charge;
    nw_coc[1] = nw_coc[1] / total_charge;
    nw_coc[2] = nw_coc[2] / total_charge;

    // Get center of charge for madness
    std::vector<double> mad_coc(3, 0);
    for (size_t i = 0; i < molecule.natom(); ++i) {
        const Atom& atom = molecule.get_atom(i);
        int charge = atom.atomic_number;
        mad_coc[0] += atom.x * charge;
        mad_coc[1] += atom.y * charge;
        mad_coc[2] += atom.z * charge;
    }
    mad_coc[0] = mad_coc[0] / total_charge;
    mad_coc[1] = mad_coc[1] / total_charge;
    mad_coc[2] = mad_coc[2] / total_charge;

    // Now translate MADNESS to have same coc as NWChem
    Tensor<double> translation(3);
    for (unsigned int i = 0; i < 3; i++) {
        translation[i] = mad_coc[i] - nw_coc[i];
    }
    if (world.rank()==0) print("norm of translation NWChem -- madness", translation.normf());
    if (translation.normf()>1.e-13) {
        molecule.translate(translation);
    } else {
        if (world.rank()==0) print("no translation needed");
    }

    // Now construct the rotation such that the overlap between NWChem
    // and MADNESS is maximized.
    // First need the locations in a tensor for manipulations
    Tensor<double> nw_coords(nwchem.atoms.size(), 4);
    Tensor<double> mad_coords(molecule.natom(), 4);
    for (unsigned int i = 0; i < nwchem.atoms.size(); i++) {
        nw_coords(i, 0) = nwchem.atoms[i].position[0];
        nw_coords(i, 1) = nwchem.atoms[i].position[1];
        nw_coords(i, 2) = nwchem.atoms[i].position[2];
        nw_coords(i, 3) = symbol_to_atomic_number(nwchem.atoms[i].symbol) * 1000.0;

        const Atom& atom = molecule.get_atom(i);
        mad_coords(i, 0) = atom.x;
        mad_coords(i, 1) = atom.y;
        mad_coords(i, 2) = atom.z;
        mad_coords(i, 3) = atom.atomic_number * 1000.0;
    }

    // Using polar decomp to construct rotation
    Tensor<double> q = inner(transpose(mad_coords), nw_coords);
    Tensor<double> VT(4, 4);
    Tensor<double> U(4, 4);
    Tensor<double> sigma(4);
    svd(q, U, sigma, VT);
    q = inner(U, VT);
    auto rotation = q(Slice(0, 2), Slice(0, 2));

    // check if rotation is the identity matrix
    auto id=copy(rotation);
    for (int i=0; i<3; i++) id(i,i)-=1.0;
    if (world.rank()==0) print("norm of rotation NWChem -- madness", id.normf());
    if (id.normf() < 1.e-13) {
        if (world.rank() == 0) print("no rotation needed");
    } else {
        // Rotate the molecule
        molecule.rotate(rotation);
    }

    // And rotate
    if (world.rank() == 0 && param.print_level() > 3) print("New MADNESS coordinates:");
    for (size_t i = 0; i < molecule.natom(); ++i) {
        const Atom& atom = molecule.get_atom(i);
        if (world.rank() == 0 && param.print_level() > 3)
            print(atomic_number_to_symbol(atom.atomic_number), atom.x, atom.y, atom.z);
    }

    // Construct nuclear potential
    make_nuclear_potential(world);
    real_function_3d vnuc = potentialmanager->vnuclear();

    // Pull out occupation numbers. NWChem orders occupied orbitals first, so
    // the first nmo_alpha MOs are the occupieds followed by the lowest virtuals.
    MADNESS_CHECK_THROW(nwchem.occupancies.size() >= size_t(param.nmo_alpha()) and
                        nwchem.energies.size() >= size_t(param.nmo_alpha()),
                        "NWChem file holds fewer alpha MOs than requested (nalpha + nvalpha)");
    aocc = tensorT(param.nmo_alpha());
    for (int i = 0; i < param.nmo_alpha(); i++) {
        // NWChem stores closed shell calculations as the alpha orbital set with
        // occupation 2; MADNESS stores two identical sets with occupation 1.
        // No fractional occupations, and nothing occupied beyond nalpha.
        if (i < param.nalpha()) {
            MADNESS_CHECK_THROW(nwchem.occupancies[i] == 2.0 or nwchem.occupancies[i] == 1.0,
                                "NWChem alpha occupation is neither 1 nor 2 within nalpha");
            aocc[i] = 1.0;
        } else {
            MADNESS_CHECK_THROW(nwchem.occupancies[i] == 0.0,
                                "NWChem alpha orbital beyond nalpha is occupied");
        }
    }

    // Pull out energies
    aeps = tensorT(param.nmo_alpha());
    for (int i = 0; i < param.nmo_alpha(); i++) {
        aeps[i] = nwchem.energies[i];
    }

    // Create the orbitals as madness functions
    // Just create the vector of atomic orbitals
    // and use the vector of MO coefficients and
    // the transform function, then take the first
    // nmo_alpha orbitals.
    if (world.rank() == 0 && param.print_level() > 3)
        print("\nCreating MADNESS functions from the NWChem orbitals.");

    // Cast the 'basis_set' into a gaussian basis
    // and iterate over it
    vector_real_function_3d temp1;
    int i = 0;
    for (auto basis: slymer::cast_basis<slymer::GaussianFunction>(nwchem.basis_set)) {
        // Get the center of gaussian as its special point
        std::vector<coord_3d> centers;
        coord_3d r;
        r[0] = basis.get().center[0];
        r[1] = basis.get().center[1];
        r[2] = basis.get().center[2];
        centers.push_back(r);

        // Now make the function
        temp1.push_back(factoryT(world).functor(functorT(new slymer::Gaussian_Functor(basis.get(), centers))));
        if (world.rank() == 0 and i % 10 == 0 and i != 0 && param.print_level() > 3)
            print("Created", i, "functions.");
        i++;
    }
    if (world.rank() == 0 && param.print_level() > 3) print("Finished creating", temp1.size(), "functions.");

    // Transform ao's now
    vector_real_function_3d temp = transform(world, temp1, nwchem.MOs, vtol, true);

    // Now save all aos and the first nmo_alpha amo
    MADNESS_CHECK_THROW(temp.size() >= size_t(param.nmo_alpha()),
                        "NWChem file holds fewer alpha MOs than requested (nalpha + nvalpha)");
    for (unsigned int i = 0; i < temp1.size(); i++) {
        // Save all AOs
        ao.push_back(copy(temp1[i]));

        if (i < unsigned(param.nmo_alpha())) {
            amo.push_back(copy(temp[i]));
        }
    }

    // Clean up
    truncate(world, amo);
    normalize(world, amo);

    if (world.rank() == 0 && param.print_level() > 3) print("\ngrouping alpha orbitals into sets");
    aset = group_orbital_sets(world, aeps, aocc, param.nmo_alpha());

    // Now for betas
    if (param.nbeta() && !param.spin_restricted()) {

        // Pull out occupation numbers, as for alpha
        MADNESS_CHECK_THROW(nwchem.beta_occupancies.size() >= size_t(param.nmo_beta()) and
                            nwchem.beta_energies.size() >= size_t(param.nmo_beta()),
                            "NWChem file holds fewer beta MOs than requested (nbeta + nvbeta)");
        bocc = tensorT(param.nmo_beta());
        for (int i = 0; i < param.nmo_beta(); i++) {
            if (i < param.nbeta()) {
                MADNESS_CHECK_THROW(nwchem.beta_occupancies[i] == 1.0,
                                    "NWChem beta occupation is not 1 within nbeta");
                bocc[i] = 1.0;
            } else {
                MADNESS_CHECK_THROW(nwchem.beta_occupancies[i] == 0.0,
                                    "NWChem beta orbital beyond nbeta is occupied");
            }
        }

        // Pull out energies
        beps = tensorT(param.nmo_beta());
        for (int i = 0; i < param.nmo_beta(); i++) {
            beps[i] = nwchem.beta_energies[i];
        }

        // Transform ao's now
        temp = transform(world, temp1, nwchem.beta_MOs, vtol, true);

        // Now take the first nmo_beta bmo
        MADNESS_CHECK_THROW(temp.size() >= size_t(param.nmo_beta()),
                            "NWChem file holds fewer beta MOs than requested (nbeta + nvbeta)");
        for (unsigned int i = 0; i < std::min(temp1.size(), size_t(param.nmo_beta())); i++) {
            bmo.push_back(copy(temp[i]));
        }

        // Clean up
        truncate(world, bmo);
        normalize(world, bmo);

        if (world.rank() == 0 && param.print_level() > 3) print("\ngrouping beta orbitals into sets");
        bset = group_orbital_sets(world, beps, bocc, param.nmo_beta());
    }

    END_TIMER(world, "read nwchem file");


}


void SCF::initial_guess_ao_eigenvectors(World& world, tensorT& c, tensorT& e) {
    PROFILE_MEMBER_FUNC(SCF);
    START_TIMER(world);
    // No guard on `restart` any more: reaching the atomic guess is a legitimate
    // outcome of any restart mode except the explicit ones, which throw rather
    // than fall back (see SCF::get_initial_orbitals). The nwchem guard stays --
    // with an nwfile named, `aobasis` was read from that file (SCF.cc, the ctor),
    // so an atomic guess here would be built in the wrong basis.
    MADNESS_CHECK_THROW(param.nwfile()=="none","no nwchem in SCF::initial_guess");

    // recalculate initial guess density matrix without core orbitals
    if (!molecule.parameters.pure_ae()) {
        for (size_t iatom = 0; iatom < molecule.natom(); iatom++) {
            if (molecule.get_pseudo_atom(iatom)) {
                double zeff = molecule.get_atom_charge(iatom);
                int atn = molecule.get_atomic_number(iatom);
                aobasis.modify_dmat_psp(atn, zeff);
            }
        }
    }

    // Use the initial density and potential to generate a better process map
    functionT rho =
            factoryT(world).functor(
                    functorT(
                            new MolecularGuessDensityFunctor(molecule,
                                                             aobasis))).truncate_on_project();
    double nel = rho.trace();
    if (world.rank() == 0 and param.print_level() > 3)
        print("guess dens trace", nel);
    END_TIMER(world, "guess density");
    rho.scale(std::round(nel) / nel);

    if (world.size() > 1) {
        START_TIMER(world);
        LoadBalanceDeux<3> lb(world);
        real_function_3d vnuc;
        if (molecule.parameters.psp_calc()) {
            vnuc = gthpseudopotential->vlocalpot();
        } else if (molecule.parameters.pure_ae()) {
            vnuc = potentialmanager->vnuclear();
        } else {
            vnuc = potentialmanager->vnuclear();
            vnuc = vnuc + gthpseudopotential->vlocalpot();
        }

        lb.add_tree(vnuc,
                    lbcost<double, 3>(param.vnucextra() * 1.0, param.vnucextra() * 8.0), false);
        lb.add_tree(rho, lbcost<double, 3>(1.0, 8.0), true);

        FunctionDefaults<3>::redistribute(world, lb.load_balance(param.get<int>("loadbalparts")));
        END_TIMER(world, "guess loadbal");
    }

    // Diag approximate fock matrix to get initial mos
    functionT vlocal;
    if (param.nalpha() + param.nbeta() > 1) {
        START_TIMER(world);
        real_function_3d vnuc;
        if (molecule.parameters.psp_calc()) {
            vnuc = gthpseudopotential->vlocalpot();
        } else if (molecule.parameters.pure_ae()) {
            vnuc = potentialmanager->vnuclear();
        } else {
            vnuc = potentialmanager->vnuclear();
            vnuc = vnuc + gthpseudopotential->vlocalpot();
        }
        vlocal = vnuc + apply(*coulop, rho);
        END_TIMER(world, "guess Coulomb potn");
        START_TIMER(world);
        vlocal = vlocal + make_lda_potential(world, rho);
        vlocal.truncate();
        END_TIMER(world, "guess lda potn");
    } else {
        real_function_3d vnuc;
        if (molecule.parameters.psp_calc()) {
            vnuc = gthpseudopotential->vlocalpot();
        } else if (molecule.parameters.pure_ae()) {
            vnuc = potentialmanager->vnuclear();
        } else {
            vnuc = potentialmanager->vnuclear();
            vnuc = vnuc + gthpseudopotential->vlocalpot();
        }
        vlocal = vnuc;
    }
    rho.clear();
    vlocal.reconstruct();
    if (world.size() > 1) {
        START_TIMER(world);
        LoadBalanceDeux<3> lb(world);
        real_function_3d vnuc;
        if (molecule.parameters.psp_calc()) {
            vnuc = gthpseudopotential->vlocalpot();
        } else if (molecule.parameters.pure_ae()) {
            vnuc = potentialmanager->vnuclear();
        } else {
            vnuc = potentialmanager->vnuclear();
            vnuc = vnuc + gthpseudopotential->vlocalpot();
        }
        lb.add_tree(vnuc,
                    lbcost<double, 3>(param.vnucextra() * 1.0, param.vnucextra() * 8.0), false);
        for (unsigned int i = 0; i < ao.size(); ++i) {
            lb.add_tree(ao[i], lbcost<double, 3>(1.0, 8.0), false);
        }
        FunctionDefaults<3>::redistribute(world, lb.load_balance(param.get<int>("loadbalparts")));
        END_TIMER(world, "guess loadbal");
    }
    START_TIMER(world);
    tensorT overlap = matrix_inner(world, ao, ao, true);
    END_TIMER(world, "guess overlap");
    START_TIMER(world);

    tensorT kinetic(ao.size(), ao.size());
    {
        distmatT dkinetic = kinetic_energy_matrix(world, ao);
        dkinetic.copy_to_replicated(kinetic);
    }
    END_TIMER(world, "guess Kinet potn");

    START_TIMER(world);
    reconstruct(world, ao);
    vlocal.reconstruct();
    vecfuncT vpsi;

    //debug plots:
    /*{
            int npt=1001;
            functionT rhotmp =
                factoryT(world).functor(
                                        functorT(
                                                 new MolecularGuessDensityFunctor(molecule,
                                                                                  aobasis))).truncate_on_project();
            functionT vlda=make_lda_potential(world, rhotmp);
            functionT coul=apply(*coulop, rhotmp);
            plot_line("vlocal.dat",npt, {0.0,0.0,-50.0}, {0.0,0.0,50.0}, vlocal);
            plot_line("vcoul.dat",npt, {0.0,0.0,-50.0}, {0.0,0.0,50.0}, vcoul);
            plot_line("vlda.dat",npt, {0.0,0.0,-50.0}, {0.0,0.0,50.0}, vlda);
            plot_line("dens.dat",npt, {0.0,0.0,-50.0}, {0.0,0.0,50.0}, rhotmp);

            if (!param.pure_ae && !param.psp_calc){
                real_function_3d vloc_ae;
                vloc_ae = potentialmanager->vnuclear();
                vloc_ae.reconstruct();
                plot_line("vlocal_ae.dat",npt, {0.0,0.0,-50.0}, {0.0,0.0,50.0}, vloc_ae);
                real_function_3d vloc_psp;
                vloc_psp = gthpseudopotential->vlocalpot();
                vloc_psp.reconstruct();
                plot_line("vlocal_psp.dat",npt, {0.0,0.0,-50.0}, {0.0,0.0,50.0}, vloc_psp);
            }
        }*/

    //vlocal treated in psp includes psp and ae contribution so don't need separate clause for mixed psp/AE
    if (!molecule.parameters.pure_ae()) {
        double enl;
        tensorT occ = tensorT(ao.size());
        for (int i = 0; i < param.nalpha(); ++i) {
            occ[i] = 1.0;
        }
        for (int i = param.nalpha(); size_t(i) < ao.size(); ++i) {
            occ[i] = 0.0;
        }
        vpsi = gthpseudopotential->apply_potential(world, vlocal, ao, occ, enl);
    } else {
        vpsi = mul_sparse(world, vlocal, ao, vtol);
    }

    compress(world, vpsi);
    truncate(world, vpsi);
    compress(world, ao);
    tensorT potential = matrix_inner(world, vpsi, ao, true);
    vpsi.clear();
    tensorT fock = kinetic + potential;
    fock = 0.5 * (fock + transpose(fock));

    //debug printing
    /*double ep = 0.0;
        double ek = 0.0;
        for(int i = 0;i < ao.size();++i){
            ep += potential(i, i);
            ek += kinetic(i, i);
            std::cout << "pot/kin " << i << "  " << potential(i,i) << "  "<< kinetic(i,i) << std::endl;
        }

        if(world.rank() == 0){
            printf("\n              epot, ekin, efock %16.8f  %16.8f  %16.8f\n", ek, ep, ek+ep);
     */

    END_TIMER(world, "guess fock");

    START_TIMER(world);
    sygvp(world, fock, overlap, 1, c, e);
    END_TIMER(world, "guess eigen sol");
    print_meminfo(world.rank(), "guess eigen sol");

    // NAR 7/5/2013
    // commented out because it generated a lot of output
    // if(world.rank() == 0 && 0){
    //   print("initial eigenvalues");
    //   print(e);
    //   print("\n\nWSTHORNTON: initial eigenvectors");
    //   print(c);
    // }

}


void SCF::initial_guess(World& world) {
    PROFILE_MEMBER_FUNC(SCF);
    tensorT c, e;
    initial_guess_ao_eigenvectors(world, c, e);

    START_TIMER(world);
    compress(world, ao);

    unsigned int ncore = 0;
    if (molecule.parameters.core_type() != "none") {
        ncore = molecule.n_core_orb_all();
    }

    // The constructor checked the basis size against the input nmo; the virtual
    // step-down may have raised nmo since.
    MADNESS_CHECK_THROW(size_t(ncore + std::max(param.nmo_alpha(), param.nmo_beta())) <= ao.size(),
                        "too few AO basis functions for the requested number of orbitals");
    amo = transform(world, ao, c(_, Slice(ncore, ncore + param.nmo_alpha() - 1)), vtol, true);
    truncate(world, amo);
    normalize(world, amo);
    aeps = e(Slice(ncore, ncore + param.nmo_alpha() - 1));

    aocc = tensorT(param.nmo_alpha());
    for (int i = 0; i < param.nalpha(); ++i)
        aocc[i] = 1.0;

    if (world.rank() == 0 and param.print_level() > 3) print("grouping alpha orbitals into sets");
    aset = group_orbital_sets(world, aeps, aocc, param.nmo_alpha());

    if (param.nbeta() && !param.spin_restricted()) {
        bmo = transform(world, ao, c(_, Slice(ncore, ncore + param.nmo_beta() - 1)), vtol, true);
        truncate(world, bmo);
        normalize(world, bmo);
        beps = e(Slice(ncore, ncore + param.nmo_beta() - 1));
        bocc = tensorT(param.nmo_beta());
        for (int i = 0; i < param.nbeta(); ++i)
            bocc[i] = 1.0;

        if (world.rank() == 0 and param.print_level() > 3) print("grouping beta orbitals into sets");
        bset = group_orbital_sets(world, beps, bocc, param.nmo_beta());

    }
    END_TIMER(world, "guess orbital grouping");
}

bool SCF::pad_virtuals_from_guess(World& world) {
    PROFILE_MEMBER_FUNC(SCF);
    const size_t na = amo.size(), nb = bmo.size();
    const bool pad_a = na < size_t(param.nmo_alpha());
    const bool pad_b = param.have_beta() && nb < size_t(param.nmo_beta());
    if (!pad_a && !pad_b) return false;
    MADNESS_CHECK_THROW(na >= size_t(param.nalpha()) && (!param.have_beta() || nb >= size_t(param.nbeta())),
                        "restart archive holds fewer orbitals than are occupied");
    if (world.rank() == 0 && param.print_level() > 1)
        printf("padding %ld alpha and %ld beta virtuals from the atomic guess\n",
               pad_a ? long(param.nmo_alpha() - na) : 0L, pad_b ? long(param.nmo_beta() - nb) : 0L);

    reset_aobasis(param.aobasis());
    ao = project_ao_basis(world, aobasis);
    make_nuclear_potential(world);
    tensorT c, e;
    initial_guess_ao_eigenvectors(world, c, e);
    const size_t ncore = (molecule.parameters.core_type() != "none") ? molecule.n_core_orb_all() : 0;

    // Append guess eigenvectors above the loaded block. Frozen references must
    // retain their exact functions: orthonormalize also normalizes its inputs.
    auto pad = [&](vecfuncT& mo, tensorT& eps, tensorT& occ, std::vector<int>& set, const size_t nmo) {
        const size_t nload = mo.size();
        if (nload >= nmo) return;
        MADNESS_CHECK_THROW(ncore + nmo <= ao.size(), "too few AO basis functions for the requested number of orbitals");
        MADNESS_CHECK_THROW(size_t(eps.size()) >= nload && size_t(occ.size()) >= nload, "restart archive eps/occ shorter than its orbitals");
        vecfuncT guess = transform(world, ao, c(_, Slice(ncore + nload, ncore + nmo - 1)), vtol, true);
        if (param.freeze_occupied()) {
            auto work = copy(world, mo);
            work.insert(work.end(), guess.begin(), guess.end());
            orthonormalize(world, work, int(nload));
            mo.insert(mo.end(), work.begin() + static_cast<vecfuncT::difference_type>(nload), work.end());
        } else {
            mo.insert(mo.end(), guess.begin(), guess.end());
            orthonormalize(world, mo, int(nload));
        }
        const long n = long(nmo);
        tensorT eps_new(n), occ_new(n);
        for (size_t j = 0; j < nload; ++j) { eps_new[j] = eps[j]; occ_new[j] = occ[j]; }
        for (size_t j = nload; j < nmo; ++j) eps_new[j] = e[ncore + j];
        eps = eps_new;
        occ = occ_new;
        set = group_orbital_sets(world, eps, occ, int(nmo));
    };
    pad(amo, aeps, aocc, aset, param.nmo_alpha());
    if (pad_b) pad(bmo, beps, bocc, bset, param.nmo_beta());
    return true;
}


/// group orbitals into sets of similar orbital energies for localization

/// @param[in]	eps	orbital energies
/// @param[in]	occ	occupation numbers
/// @param[in]	nmo number of MOs for the given spin
/// @return		vector of length nmo with the set index for each MO
std::vector<int> SCF::group_orbital_sets(World& world, const tensorT& eps,
                                         const tensorT& occ, const int nmo) const {
    PROFILE_MEMBER_FUNC(SCF);

    std::vector<int> set = std::vector<int>(static_cast<size_t>(nmo), 0);
    for (int i = 1; i < nmo; ++i) {
        set[i] = set[i - 1];
        // Only the new/boys localizers can tolerate not separating out the core orbitals
        if (param.localize_pm() && (eps[i] - eps[i - 1] > 1.5 || occ[i] != 1.0)) ++(set[i]);
    }

    // pretty print out
    int lo = 0;
    int iset = 0;
    for (size_t i = 0; i < set.size(); ++i) {
        if (iset != set[i]) {
            if (world.rank() == 0 and (param.print_level() > 3)) print("set ", iset++, "  ", lo, " - ", i - 1);
            lo = i;
        }
    }
    if (world.rank() == 0 and (param.print_level() > 3)) print("set ", iset, "  ", lo, " - ", nmo - 1);
    return set;
}


void SCF::apply_explicit_occupations(World& world) {
    auto apply = [&](tensorT& occ, const std::vector<double>& input, const char* label) {
        if (input.empty()) return;
        MADNESS_CHECK_THROW(long(input.size()) <= occ.size(), "explicit occupations exceed the number of orbitals");
        for (size_t i = 0; i < input.size(); ++i) occ[i] = input[i];
        if (world.rank() == 0 && param.print_level() > 1) {
            printf("  explicit %s occupations:", label);
            for (long i = 0; i < occ.size(); ++i) printf(" %.0f", occ[i]);
            printf("\n");
        }
    };
    apply(aocc, param.aocc(), "alpha");
    if (param.have_beta()) apply(bocc, param.bocc(), "beta");
}


void SCF::initial_load_bal(World& world) {
    PROFILE_MEMBER_FUNC(SCF);
    LoadBalanceDeux<3> lb(world);
    real_function_3d vnuc;
    if (molecule.parameters.psp_calc()) {
        vnuc = gthpseudopotential->vlocalpot();
    } else if (molecule.parameters.pure_ae()) {
        vnuc = potentialmanager->vnuclear();
    } else {
        vnuc = potentialmanager->vnuclear();
        vnuc = vnuc + gthpseudopotential->vlocalpot();
    }
    lb.add_tree(vnuc, lbcost<double, 3>(param.vnucextra() * 1.0, param.vnucextra() * 8.0));

    FunctionDefaults<3>::redistribute(world, lb.load_balance(param.loadbalparts()));
}

functionT SCF::make_density(World& world, const tensorT& occ,
                            const vecfuncT& v) const {
    PROFILE_MEMBER_FUNC(SCF);
    vecfuncT vsq = square(world, v);
    compress(world, vsq);
    functionT rho = factoryT(world);
    rho.compress();
    for (unsigned int i = 0; i < vsq.size(); ++i) {
        if (occ[i]) rho.gaxpy(1.0, vsq[i], occ[i], false);
    }
    world.gop.fence();
    vsq.clear();
    return rho;
}

functionT SCF::make_density(World& world, const tensorT& occ,
                            const cvecfuncT& v) {
    PROFILE_MEMBER_FUNC(SCF);
    reconstruct(world, v); // For max parallelism
    std::vector<functionT> vsq(v.size());
    for (unsigned int i = 0; i < v.size(); i++) {
        vsq[i] = abssq(v[i], false);
    }
    world.gop.fence();

    compress(world, vsq); // since will be using gaxpy for accumulation
    functionT rho = factoryT(world);
    rho.compress();

    for (unsigned int i = 0; i < vsq.size(); ++i) {
        if (occ[i])
            rho.gaxpy(1.0, vsq[i], occ[i], false);

    }
    world.gop.fence();
    vsq.clear();
    rho.truncate();

    return rho;
}

std::vector<poperatorT> SCF::make_bsh_operators(World& world, const tensorT& evals,
    const CalculationParameters& param) {
    PROFILE_MEMBER_FUNC(SCF);
    int nmo = evals.dim(0);
    std::vector<poperatorT> ops(nmo);
    double tol = FunctionDefaults<3>::get_thresh();
    for (int i = 0; i < nmo; ++i) {
        double eps = evals(i);
        if (eps > 0) {
            if (world.rank() == 0 and (param.print_level() > 3)) {
                print("bsh: warning: positive eigenvalue", i, eps);
            }
            eps = -0.1;
        }

        ops[i] = poperatorT(
                BSHOperatorPtr3D(world, sqrt(-2.0 * eps), param.lo(), tol));
    }

    return ops;
}


// Used only for initial guess that is always spin-restricted LDA
functionT SCF::make_lda_potential(World& world, const functionT& arho) {
    PROFILE_MEMBER_FUNC(SCF);
    functionT vlda = copy(arho);
    vlda.reconstruct();
    vlda.unaryop(xc_lda_potential());
    return vlda;
}

vecfuncT SCF::apply_potential(World& world, const tensorT& occ,
                              const vecfuncT& amo,
                              const functionT& vlocal, double& exc, double& enl, int ispin) {
    PROFILE_MEMBER_FUNC(SCF);
    functionT vloc = copy(vlocal);
    exc = 0.0;
    enl = 0.0;

    vecfuncT Vpsi;
    print_meminfo(world.rank(), "V*psi");
    if (xc.hf_exchange_coefficient()) {
        START_TIMER(world);
        Exchange<double, 3> K(world, this, ispin);

        K.set_algorithm(Exchange<double,3>::string2algorithm(param.hfexalg()));
        // the symmetric tiling needs the bra a common weight of the argument
        // (here bra = ket = the occupied amo); with virtuals present
        // (nvalpha/nvbeta > 0) the argument vector is longer than K's occupied
        // bra/ket and the symmetric pair batching must not be used.
        long nocc_in_k = 0;
        for (long i = 0; i < occ.size(); ++i)
            if (occ(i) > 0.0) ++nocc_in_k;
        K.set_symmetric(size_t(nocc_in_k) == amo.size()).set_printlevel(param.print_level());
        K.set_macro_task_info(MacroTaskInfo::preset("default"));
        K.set_macro_task_info(param.memory());
        K.set_batch_granularity(param.hfex_granularity());
        K.set_accumulation_mode(param.hfex_accumulation());
        K.set_cost_aware_assignment(param.hfex_cost_aware());
        K.set_apply_screen(param.hfex_apply_screen());
        K.set_mo_order(param.hfex_mo_order());

        vecfuncT Kamo = K(amo);
        tensorT excv = inner(world, Kamo, amo);
        double exchf = 0.0;
        for (unsigned long i = 0; i < amo.size(); ++i) {
            exchf -= 0.5 * excv[i] * occ[i];
        }
        if (!xc.is_spin_polarized()) exchf *= 2.0;
        Vpsi=-xc.hf_exchange_coefficient()* Kamo;
        Kamo.clear();
        END_TIMER(world, "HF exchange");
        exc = exchf * xc.hf_exchange_coefficient() + exc;
    }
    else {
      Vpsi = zero_functions<double,3>(world, amo.size());	  
    }

    // compute the local DFT potential for the MOs
    // the operator has to outlive this block: a meta-gga also contributes a
    // non-multiplicative term, which is applied to the orbitals further down
    std::shared_ptr<XCOperator<double, 3> > xcoperator;
    if (xc.is_dft() && !(xc.hf_exchange_coefficient() == 1.0)) { //??RJH?? Won't this incorrectly exclude hybrid DFT with coeff=1.0?
        START_TIMER(world);

        xcoperator.reset(new XCOperator<double, 3>(world, this, ispin, param.dft_deriv()));
        xcoperator->set_print_level(param.print_level());
        // the kinetic energy density is orbital-dependent, so unlike the density
        // it cannot be recovered from what the ctor is given
        // occupations included on purpose: amo/bmo are sized nmo and carry the
        // virtuals, which must not contribute to tau
        if (xcoperator->has_tau_term())
            xcoperator->set_tau(this->amo, this->aocc, this->bmo, this->bocc);
        // accumulate: for a hybrid, exc already holds the exact-exchange
        // contribution from the block above. compute_xc_energy() returns the
        // spin-summed DFT energy, hence the ispin==0 guard -- it is counted once,
        // while the exchange part is accumulated per spin by the caller.
        if (ispin == 0) exc += xcoperator->compute_xc_energy();
        vloc += xcoperator->make_xc_potential();

        END_TIMER(world, "DFT potential");
    }

    vloc.truncate();
    
    // need to come back to this for psp - when is this used?
    // RJH commented this out since it seems to never do anything useful ... if pure all-electron there is not a non-local part
    // if (molecule.parameters.pure_ae()) {
    //     potentialmanager->apply_nonlocal_potential(world, amo, Vpsi);
    // }

    // compute Vpsi and truncation
    START_TIMER(world);
    // Tiling bounds the products' transient memory, which only threatens at high precision, and
    // costs nmo/ntile fences plus a truncation of every product. The untiled path was the default
    // for years; take it below the tight protocols.
    const bool tile_Vpsi = FunctionDefaults<3>::get_thresh() < 1.e-7;
    size_t min_tile = 10;
    size_t ntile = std::min(amo.size(), min_tile);
    if (!molecule.parameters.pure_ae()) {
        gaxpy(world, 1.0, Vpsi, 1.0, gthpseudopotential->apply_potential(world, vloc, amo, occ, enl));
    } else {
        if (tile_Vpsi){
            for (size_t ilo=0; ilo<amo.size(); ilo+=ntile) {
                size_t iend = std::min(ilo+ntile,amo.size());
                vecfuncT tmpamo(amo.begin()+ilo,amo.begin()+iend);
                auto tmpVpsi = mul_sparse(world, vloc, tmpamo, vtol);
                truncate(world, tmpVpsi);

                // one gaxpy per tile instead of two fences per orbital, as the untiled branch does
                vecfuncT Vpsi_tile(Vpsi.begin()+ilo, Vpsi.begin()+iend);
                gaxpy(world, 1.0, Vpsi_tile, 1.0, tmpVpsi);
            }
            END_TIMER(world, "V*psi");
        } else {
            gaxpy(world, 1.0, Vpsi, 1.0, mul_sparse(world, vloc, amo, vtol));
            END_TIMER(world, "V*psi");
            START_TIMER(world);
            truncate(world, Vpsi);
            END_TIMER(world, "Truncate Vpsi");
            print_meminfo(world.rank(), "Truncate Vpsi");
        }
    }

    // The meta-gga term -1/2 nabla.(de/dtau nabla psi_i) is an operator on the
    // orbitals, not a local potential, so it belongs in Vpsi alongside K rather
    // than in vloc. It goes in after the tiling block above, which truncates only
    // its own per-tile product and never Vpsi itself.
    if (xcoperator and xcoperator->has_tau_term()) {
        START_TIMER(world);
        gaxpy(world, 1.0, Vpsi, 1.0, xcoperator->apply_tau_term(amo));
        truncate(world, Vpsi);
        END_TIMER(world, "meta-gga tau term");
    }

    world.gop.fence();
    return Vpsi;
}

tensorT SCF::derivatives(World& world, const functionT& rho) const {
    PROFILE_MEMBER_FUNC(SCF);
    START_TIMER(world);

    vecfuncT dv(molecule.natom() * 3);
    vecfuncT du = zero_functions<double, 3>(world, molecule.natom() * 3);
    tensorT rc(molecule.natom() * 3);
    for (size_t atom = 0; atom < molecule.natom(); ++atom) {
        for (int axis = 0; axis < 3; ++axis) {
            if (molecule.get_pseudo_atom(atom)) {
                const Atom& a = molecule.get_atom(atom);
                unsigned int atype = a.atomic_number;
                const real_tensor& atom_localp = gthpseudopotential->localp[atype - 1];
                functorT func(new VLocalDerivativeFunctor(
                    atom_localp[0], atom_localp[1], atom_localp[2], atom_localp[3], atom_localp[4], atom_localp[5],
                    a.get_coords(), axis));
                dv[atom * 3 + axis] = functionT(
                    factoryT(world).functor(func).nofence().truncate_on_project().truncate_mode(0));

                if (molecule.parameters.field()[axis] != 0.0) {
                    functorT f_func(new MolecularDerivativeFunctor(molecule, atom, axis));
                    functionT f_term(factoryT(world).functor(f_func).nofence().truncate_on_project().truncate_mode(0));
                    dv[atom * 3 + axis] += f_term;
                }
            } else {
                functorT func(new MolecularDerivativeFunctor(molecule, atom, axis));
                dv[atom * 3 + axis] =
                        functionT(
                                factoryT(world).functor(func).nofence().truncate_on_project().truncate_mode(0));
                if (molecule.parameters.core_type() != "none"
                    && molecule.is_potential_defined_atom(atom)) {
                    // core potential contribution
                    func = functorT(
                            new CorePotentialDerivativeFunctor(molecule, atom,
                                                               axis));
                    du[atom * 3 + axis] = functionT(
                            factoryT(world).functor(func).truncate_on_project());

                    // core projector contribution
                    rc[atom * 3 + axis] =
                            potentialmanager->core_projector_derivative(world, amo,
                                                                        aocc, atom, axis);
                    if (!param.spin_restricted()) {
                        if (param.nbeta())
                            rc[atom * 3 + axis] +=
                                    potentialmanager->core_projector_derivative(
                                            world, bmo, bocc, atom, axis);
                    } else {
                        rc[atom * 3 + axis] *= 2 * 2;
                        // because of 2 electrons in each valence orbital bra+ket
                    }
                }
            }
        }
    }

    world.gop.fence();
    tensorT r = inner(world, rho, dv);
    world.gop.fence();
    tensorT ru = inner(world, rho, du);
    dv.clear();
    du.clear();

    if (!molecule.parameters.pure_ae() && gthpseudopotential) {
        tensorT rc_gth = gthpseudopotential->compute_nonlocal_derivatives(
            world, amo, aocc, bmo, bocc, param.spin_restricted(), param.nbeta() != 0);
        rc += rc_gth;
    }
    world.gop.fence();
    tensorT ra(r.size());
    for (size_t atom = 0; atom < molecule.natom(); ++atom) {
        for (int axis = 0; axis < 3; ++axis) {
            ra[atom * 3 + axis] = molecule.nuclear_repulsion_derivative(atom,
                                                                        axis);
        }
    }
    //if (world.rank() == 0) print("derivatives:\n", r, ru, rc, ra);
    // the D3 gradient uses the same [3*atom + axis] layout, in Ha/bohr
    r += ra + ru + rc + dispersion.gradient(world, molecule);
    END_TIMER(world, "derivatives");

    // Not printed while an optimizer is driving: these are the RAW derivatives,
    // carrying a spurious net force and torque that is routinely orders of
    // magnitude larger than the residual the optimizer converges. MolOpt prints
    // the projected gradient it actually uses (MolOpt::print_gradient), and two
    // tables differing by 100x invite the reader to conclude that no projection
    // is happening. A single-point gradient run still prints this, since there
    // it is the answer rather than an intermediate.
    if (world.rank() == 0 and (param.print_level() > 1) and not suppress_raw_gradient_print) {
        print("\n Derivatives (a.u.), raw -- translations/rotations NOT projected out"
              "\n -----------\n");
        print(
                "  atom        x            y            z          dE/dx        dE/dy        dE/dz");
        print(
                " ------ ------------ ------------ ------------ ------------ ------------ ------------");
        for (size_t i = 0; i < molecule.natom(); ++i) {
            const Atom& atom = molecule.get_atom(i);
            printf(" %5d %12.6f %12.6f %12.6f %12.6f %12.6f %12.6f\n", int(i),
                   atom.x, atom.y, atom.z, r[i * 3 + 0], r[i * 3 + 1],
                   r[i * 3 + 2]);
        }
    }
    return r;
}

tensorT SCF::dipole(World& world, const functionT& rho) const {
    PROFILE_MEMBER_FUNC(SCF);
    START_TIMER(world);
    tensorT mu(3);

    for (unsigned int axis = 0; axis < 3; ++axis) {
        std::vector<int> x(3ul, 0);
        x[axis] = true;
        functionT dipolefunc = factoryT(world)
                .functor(functorT(new MomentFunctor(x)));
        mu[axis] = -dipolefunc.inner(rho);
        mu[axis] += molecule.nuclear_dipole(axis);
    }

    if (world.rank() == 0 and (param.print_level() > 2)) {
        print("\n Dipole Moment (a.u.)\n -----------\n");
        print("     x: ", mu[0]);
        print("     y: ", mu[1]);
        print("     z: ", mu[2]);
        print(" Total Dipole Moment: ", mu.normf(), "\n");
    }
    END_TIMER(world, "dipole");

    return mu;
}

nlohmann::json SCF::population_analysis(World& world) const {
    PROFILE_MEMBER_FUNC(SCF);
    const population::PopulationAnalysis pa(world, molecule, param);
    return param.spin_restricted() ? pa.analyze(amo, aocc) : pa.analyze(amo, aocc, bmo, bocc);
}

void SCF::vector_stats(const std::vector<double>& v, double& rms,
                       double& maxabsval) const {
    PROFILE_MEMBER_FUNC(SCF);
    rms = 0.0;
    maxabsval = v[0];
    for (unsigned int i = 0; i < v.size(); ++i) {
        rms += v[i] * v[i];
        maxabsval = std::max<double>(maxabsval, std::abs(v[i]));
    }
    rms = sqrt(rms / v.size());
}

/// ~10 orbitals per rank in flight; nmo (one chunk) for small systems.
/// Shared by the tiled BSH apply and the residual transform.
static size_t bsh_tile_size(size_t nmo, size_t nranks) {
    const size_t min_tile = 10;
    return std::min(std::max<size_t>(nmo, 1), min_tile * std::max<size_t>(nranks, 1));
}

/// loose/tight divide of the bsh_apply dispatch: at thresh <= this, auto switches to
/// the memory-conservative macrotask configuration (one orbital per task).
static constexpr double BSH_TIGHT_THRESH = 1.0e-7;

vecfuncT SCF::apply_bsh_macrotask(World& world, vecfuncT& Vpsi, const tensorT& eps,
                                  const CalculationParameters& param, long batch,
                                  bool redistribute) {
    class ApplyTask : public MacroTaskOperationBase {
    public:
        ApplyTask() {
            name="apply_bsh";
        }
        typedef std::tuple<const std::vector<real_function_3d> &, const Tensor<double>&,
        const CalculationParameters&> argtupleT;
        using resultT = std::vector<real_function_3d>;

        // Owner-pinned placement (iff the operand was redistributed): owner_[j] is where
        // redistribute_to_batches put Vpsi[j]; running j's task there makes the auto_copy
        // a local fetch. owner_ MUST equal the redistribute assignment and each task must
        // span one function (batch=1). Replicated, so all ranks compute the same slot;
        // nsubworld==nranks under the redistribute. Empty => -1 (dynamic).
        std::vector<ProcessID> owner_;
        long owner_hint(const madness::Batch& batch, const long nsubworld) const override {
            if (owner_.empty() || nsubworld <= 0) return -1;
            const long b = batch.input[0].begin;
            if (b >= 0 && b < static_cast<long>(owner_.size()))
                return static_cast<long>(owner_[b]) % nsubworld;
            return b % nsubworld;   // fallback (not reached once owner_ is populated)
        }

        // called in the universe (full argtuple -> full-size result) and in each subworld
        // (batched argtuple -> batch-size result); sizing from the input vector fits both.
        resultT allocator(World &world, const argtupleT &argtuple) const {
            std::size_t n = std::get<0>(argtuple).size();
            return zero_functions_compressed<double, 3>(world, n);
        }

        resultT operator()(const std::vector<real_function_3d> &Vpsi,
            const Tensor<double>& eps, const CalculationParameters& param) const {
            // the framework deep-copied the batch into the subworld;
            // Vpsi.front().world() IS the subworld
            World& world = Vpsi.front().world();
            MADNESS_CHECK_THROW(eps.ndim()==1,"need a 1D tensor for eps in ApplyTask");
            // slice eps to this task's batch (Slice end inclusive; full-size batch -> -1).
            const long b = batch.input[0].begin;
            const long e = batch.input[0].is_full_size() ? eps.size() : batch.input[0].end;
            Tensor<double> batched_eps=eps(Slice(b, e-1));
            MADNESS_CHECK_THROW(batched_eps.size()==static_cast<long>(Vpsi.size()),
                                "batched eps size mismatch in ApplyTask");
            std::vector<poperatorT> ops = make_bsh_operators(world, batched_eps,param);
            vecfuncT tmp_Vpsi = Vpsi;   // shallow copies; set_thresh mutates impl state
            set_thresh(world, tmp_Vpsi, FunctionDefaults<3>::get_thresh());
            // in-subworld apply+truncate; framework overhead = outer timer - this
            const bool instr = param.print_level() >= 10;
            const double in_gb = instr ? get_size(world, tmp_Vpsi) : 0.0;
            const double w0 = wall_time();
            vecfuncT new_psi = apply(world, ops, tmp_Vpsi);
            const double w1 = wall_time();
            truncate(world, new_psi);   // in-subworld so the universe gaxpy stays small
            const double w2 = wall_time();
            if (instr and world.rank() == 0)
                printf("  [ApplyTask sw nrank=%d nfunc=%zu apply=%.2fs truncate=%.2fs in=%.3fGB out=%.3fGB]\n",
                       world.size(), tmp_Vpsi.size(), w1 - w0, w2 - w1, in_gb,
                       get_size(world, new_psi));
            return new_psi;
        }
    };

    START_TIMER(world);
    ApplyTask apply_task;
    MADNESS_CHECK_THROW(!redistribute || batch == 1,
                        "the BSH operand redistribute requires batch=1 (one owner per task)");
    // cost-balanced assignment, computed UP FRONT from Vpsi's original distribution;
    // it drives BOTH the redistribute and owner_hint -- they MUST share one assignment
    std::vector<ProcessID> bsh_owner;
    if (redistribute) {
        bsh_owner = assign_cost_aware(function_costs(world, Vpsi), world.size());
        apply_task.owner_ = bsh_owner;
    }
    if (batch > 0) {
        apply_task.partitioner->set_max_batch_size(batch);
        apply_task.partitioner->set_min_batch_size(batch);
    }
    auto factory = MacroTaskQFactory(world);
    // small_memory = StoreFunctionViaPointer: pointers in the cloud, coeffs streamed
    factory.set_policy(MacroTaskInfo::preset("small_memory"));
    // owner-pinning needs nworld==nranks (subworld slot == physical rank)
    if (redistribute) factory.set_nworld(world.size());
    // printlevel 5 (not 3) so printtimings_detail fires -> the BSH taskq prints its own
    // "finalize gaxpy (sw->universe)" line; still <10 so no per-task debug flood.
    if (param.print_level() >= 10) factory.set_printlevel(5);
    MacroTask macrotask(world, apply_task, factory);
    const bool instr = param.print_level() >= 10;
    const double vpsi_gb = instr ? get_size(world, Vpsi) : 0.0;
    // localize Vpsi up front -- no convolution running, so the move runs at transport
    // speed; the auto_copy then fetches locally. Streams, no 2x transient.
    if (redistribute) {
        const double t0 = wall_time();
        redistribute_to_batches(world, Vpsi, bsh_owner);
        if (instr) {
            double rss = madness::get_rss_usage_in_GB();
            world.gop.max(rss);
            if (world.rank() == 0)
                printf("  [BSH redistribute: Vpsi -> single-owner (%zu funcs) in %.2fs | peakRSS max=%.2fGB/rank]\n",
                       Vpsi.size(), wall_time() - t0, rss);
        }
    }
    vecfuncT new_psi = macrotask(Vpsi, eps, param);
    Vpsi.clear();
    world.gop.fence();
    if (instr) {
        const double newpsi_gb = get_size(world, new_psi);
        // fence-free getrusage high-water; rss_max = worst rank, rss_tot = sum
        double rss_max = madness::get_rss_usage_in_GB();
        double rss_tot = rss_max;
        world.gop.max(rss_max); world.gop.sum(rss_tot);
        if (world.rank() == 0) {
            auto cs = macrotask.get_taskq()->get_cloud_statistics();
            printf("  [BSH macrotask: held Vpsi=%.2fGB (%.3f/rank) result=%.2fGB | "
                   "comm deep-copy max=%.2fs av=%.2fs | cloud-read max=%.2fs | write=%.2fs | tgt-repl=%.2fs"
                   " | peakRSS max=%.2fGB/rank tot=%.2fGB]\n",
                   vpsi_gb, vpsi_gb/std::max<int>(1,world.size()), newpsi_gb,
                   cs.value("copy_time_max_s",-1.0), cs.value("copy_time_av_s",-1.0),
                   cs.value("reading_time_max_s",-1.0), cs.value("writing_time_s",-1.0),
                   cs.value("target_replication_time_s",-1.0),
                   rss_max, rss_tot);
        }
    }
    END_TIMER(world, "Apply BSH (macrotask)");
    return new_psi;
}

/// Tiled apply: bounds the nonstandard working set to ~10 orbitals/rank (bsh_tile_size);
/// the untiled apply converts every orbital at once and OOMs large systems. Consumes Vpsi.
vecfuncT SCF::apply_bsh_tiled(World& world, vecfuncT& Vpsi, const tensorT& eps,
                              const CalculationParameters& param) {
    START_TIMER(world);
    const size_t nfunc = Vpsi.size();
    const size_t ntile = bsh_tile_size(nfunc, world.size());
    vecfuncT new_psi(nfunc);
    for (size_t ilo=0; ilo<nfunc; ilo+=ntile) {
        size_t iend = std::min(ilo+ntile,nfunc);
        vecfuncT tmp_Vpsi(Vpsi.begin()+ilo,Vpsi.begin()+iend);
        // eps(i) == min(-0.05, fock(i,i)) for the whole vector; slice it for this tile.
        tensorT tmp_eps = eps(Slice(long(ilo), long(iend)-1));
        std::vector<poperatorT> ops = make_bsh_operators(world, tmp_eps, param);
        set_thresh(world, tmp_Vpsi, FunctionDefaults<3>::get_thresh());
        vecfuncT tmp_new_psi = apply(world, ops, tmp_Vpsi);
        truncate(world, tmp_new_psi);
        // results home, inputs freed as the loop advances
        for (size_t i = ilo; i<iend; ++i){
            new_psi[i] = std::move(tmp_new_psi[i-ilo]);
            Vpsi[i].clear(false);
        }
        ops.clear();
    }
    Vpsi.clear();
    world.gop.fence();
    if (param.print_level() >= 10) {   // peak RSS, comparable to the macrotask print
        double rss_max = madness::get_rss_usage_in_GB(), rss_tot = rss_max;
        world.gop.max(rss_max); world.gop.sum(rss_tot);
        if (world.rank() == 0)
            printf("  [BSH tile: peakRSS max=%.2fGB/rank tot=%.2fGB]\n", rss_max, rss_tot);
    }
    END_TIMER(world, "Apply BSH");
    return new_psi;
}

/// Single un-tiled apply (small systems / debugging). Consumes Vpsi.
vecfuncT SCF::apply_bsh_plain(World& world, vecfuncT& Vpsi, const tensorT& eps,
                              const CalculationParameters& param) {
    START_TIMER(world);
    std::vector<poperatorT> ops = make_bsh_operators(world, eps, param);
    set_thresh(world, Vpsi, FunctionDefaults<3>::get_thresh());
    vecfuncT new_psi = apply(world, ops, Vpsi);
    ops.clear();
    Vpsi.clear();
    world.gop.fence();
    if (param.print_level() >= 10) {
        double rss_max = madness::get_rss_usage_in_GB(), rss_tot = rss_max;
        world.gop.max(rss_max); world.gop.sum(rss_tot);
        if (world.rank() == 0)
            printf("  [BSH plain: peakRSS max=%.2fGB/rank tot=%.2fGB]\n", rss_max, rss_tot);
    }
    END_TIMER(world, "Apply BSH");
    START_TIMER(world);
    truncate(world, new_psi);
    END_TIMER(world, "Truncate new psi");
    return new_psi;
}

SCF::OrbitalEvaluation SCF::evaluate_orbitals(World& world, bool kinetic_diagonal) {
    OrbitalEvaluation result;
    START_TIMER(world);
    result.alpha_density = make_density(world, aocc, amo);
    result.beta_density = param.nbeta()
        ? (param.spin_restricted() ? result.alpha_density : make_density(world, bocc, bmo))
        : functionT(world);
    END_TIMER(world, "Make densities");
    START_TIMER(world);
    auto rho = result.alpha_density + result.beta_density;
    rho.truncate();
    functionT vnuc;
    if (molecule.parameters.psp_calc()) vnuc = gthpseudopotential->vlocalpot();
    else if (molecule.parameters.pure_ae()) vnuc = potentialmanager->vnuclear();
    else vnuc = potentialmanager->vnuclear() + gthpseudopotential->vlocalpot();
    const double enuclear = inner(rho, vnuc);
    END_TIMER(world, "Nuclear energy");
    START_TIMER(world);
    auto vcoul = apply(*coulop, rho);
    END_TIMER(world, "Coulomb");
    const double ecoulomb = 0.5 * inner(rho, vcoul);
    rho.clear(false);
    auto vlocal = vcoul + vnuc;
    double epcm = 0.0;
    if (param.pcm_data() != "none") {
        START_TIMER(world);
        vlocal += pcm.compute_pcm_potential(vcoul);
        epcm = pcm.compute_pcm_energy();
        END_TIMER(world, "PCM");
    }
    vcoul.clear(false);
    vlocal.truncate();
    double exca = 0.0, excb = 0.0, enla = 0.0, enlb = 0.0;
    result.potential_alpha = apply_potential(world, aocc, amo, vlocal, exca, enla, 0);
    if (param.have_beta())
        result.potential_beta = apply_potential(world, bocc, bmo, vlocal, excb, enlb, 1);
    else if (param.nbeta()) enlb = enla;
    double ekina = 0.0, ekinb = 0.0;
    result.fock_alpha = make_fock_matrix(world, amo, result.potential_alpha, aocc, ekina);
    if (param.have_beta())
        result.fock_beta = make_fock_matrix(world, bmo, result.potential_beta, bocc, ekinb);
    else if (param.nbeta()) ekinb = ekina;
    if (kinetic_diagonal) {
        result.kinetic_diagonal["alpha"] = kinetic_energy_diagonal(world, amo, gradop);
        if (param.have_beta())
            result.kinetic_diagonal["beta"] = kinetic_energy_diagonal(world, bmo, gradop);
    }
    result.kinetic = ekina + ekinb;
    const double enrep = molecule.nuclear_repulsion_energy();
    const double edisp = dispersion.energy(world, molecule);
    result.energy = result.kinetic + enuclear + ecoulomb + exca + excb +
                    enrep + enla + enlb + epcm + edisp;
    result.energies = {{"e_kinetic", result.kinetic}, {"e_local", enla + enlb},
                      {"e_nuclear", enuclear}, {"e_coulomb", ecoulomb},
                      {"e_pcm", epcm}, {"e_disp", edisp}, {"e_xc", exca + excb},
                      {"e_nrep", enrep}, {"e_tot", result.energy}};
    return result;
}

SCF::OrbitalResidual SCF::evaluate_residual(World& world, OrbitalEvaluation& evaluation) {
    OrbitalResidual result;
    auto block = [&](tensorT& occ, const tensorT& matrix, const vecfuncT& psi,
                     vecfuncT& potential, const char* spin) {
        // Preserve the physical Fock matrix for final preparation/analysis.
        // Only occupied/virtual coupling is removed from the fixed-point equation.
        auto fock = copy(matrix);
        for (long i = 0; i < occ.size(); ++i)
            for (long j = 0; j < i; ++j)
                if ((occ[i] == 1.0) != (occ[j] == 1.0)) fock(i, j) = fock(j, i) = 0.0;
        double maximum = 0.0;
        auto residual = compute_residual(world, occ, fock, psi, potential, maximum,
                                         &result.components[spin]);
        result.maximum = std::max(result.maximum, maximum);
        result.functions.insert(result.functions.end(), residual.begin(), residual.end());
    };
    block(aocc, evaluation.fock_alpha, amo, evaluation.potential_alpha, "alpha");
    if (param.have_beta())
        block(bocc, evaluation.fock_beta, bmo, evaluation.potential_beta, "beta");
    world.gop.broadcast(result.maximum, 0);
    return result;
}

void SCF::prepare_final_orbitals(World& world, const OrbitalEvaluation& evaluation) {
    const double trantol = vtol / std::min(30.0, double(amo.size()));
    auto prepare = [&](vecfuncT& mo, tensorT& eps, const tensorT& matrix, int nocc, const char* spin) {
        iteration::ElapsedTimer<> timer;
        std::vector<std::pair<std::string, double>> times;
        auto fock = copy(matrix);
        if (param.do_localize()) {
            vecfuncT unused_potential; // products will be rebuilt after preparation
            canonicalize_virtuals(world, fock, mo, unused_potential, nocc, true);
            // Initial alpha/beta energies can be overlapping views of the AO
            // guess spectrum. Each spin needs its own final expectations.
            eps = tensorT(fock.dim(0));
            for (long i = 0; i < eps.size(); ++i) eps[i] = fock(i, i);
            times.emplace_back("Prepare localized orbitals", timer.lap());
        } else {
            tensorT rotation;
            auto overlap = matrix_inner(world, mo, mo, true);
            times.emplace_back("Overlap", timer.lap());
            sygvp(world, fock, overlap, 1, rotation, eps);
            times.emplace_back("Fock eigensolve", timer.lap());
            mo = transform(world, mo, rotation, trantol, true);
            truncate(world, mo);
            normalize(world, mo);
            times.emplace_back("Transform orbitals", timer.lap());
        }
        if (world.rank() == 0 && iteration::prints(iteration::verbosity(param.print_level()), iteration::needed::final_orbital_timing))
            iteration::write_value_table(std::cout, std::string("Final orbital preparation: ") + spin +
                " (wall seconds, driver rank)", times);
    };
    prepare(amo, aeps, evaluation.fock_alpha, param.nalpha(), "alpha");
    if (param.have_beta()) prepare(bmo, beps, evaluation.fock_beta, param.nbeta(), "beta");
    else if (param.nbeta()) bmo = amo;
}

SCF::RestrictedHFEvaluation SCF::evaluate_restricted_hf(World& world) {
    MADNESS_CHECK_THROW(param.spin_restricted() && param.nalpha() == param.nbeta()
                       && molecule.parameters.pure_ae() && !xc.is_dft(),
                       "saved-state evaluation requires closed-shell all-electron HF");
    // Function handles are shallow copies. Work on independent orbitals so
    // applying operators cannot change the functions about to be archived.
    auto psi = copy(world, amo);
    auto occ = copy(aocc);
    auto alpha = make_density(world, occ, psi);
    auto rho = copy(alpha);
    rho.scale(2.0);
    rho.truncate();
    auto vcoul = make_coulomb_potential(rho);
    auto vnuc = potentialmanager->vnuclear();
    auto vlocal = vcoul + vnuc;
    vlocal.truncate();
    double exchange = 0.0, nonlocal = 0.0, kinetic = 0.0;
    auto vpsi = apply_potential(world, occ, psi, vlocal, exchange, nonlocal, 0);
    auto fock = make_fock_matrix(world, psi, vpsi, occ, kinetic);
    const double energy = 2.0 * kinetic + inner(rho, vnuc) +
        0.5 * inner(rho, vcoul) + exchange + 2.0 * nonlocal + molecule.nuclear_repulsion_energy();
    // Use the same occupied/virtual decoupling as update_subspace, without
    // rotating orbitals or adding a KAIN entry.
    for (long i = 0; i < occ.size(); ++i)
        for (long j = 0; j < i; ++j)
            if ((occ[i] == 1.0) != (occ[j] == 1.0)) fock(i,j) = fock(j,i) = 0.0;
    double residual = 0.0;
    std::vector<double> components;
    compute_residual(world, occ, fock, psi, vpsi, residual, &components);
    return {alpha, energy, 2.0 * kinetic, residual, dipole(world, rho),
            {{"alpha", std::move(components)}},
            {{"alpha", kinetic_energy_diagonal(world, amo, gradop)}}};
}

vecfuncT SCF::apply_bsh(World& world, vecfuncT& Vpsi, const tensorT& eps,
                        const CalculationParameters& param) {
    // bsh_apply selects the backend (executors above; eps fed identically to all).
    // auto: macrotask when multinode (rank-local apply, no inter-node convolution comm)
    // or at tight protocol (one orbital per task bounds the working set where memory
    // binds); tile on a single node at loose/medium (no gather, no subworld copy).
    std::string bsh_apply_mode = param.bsh_apply();
    const bool tight = FunctionDefaults<3>::get_thresh() <= BSH_TIGHT_THRESH;
    long batch = 0;   // 0 = partitioner default
    if (bsh_apply_mode == "auto") {
        const long n_nodes = long(ranks_per_host(world).size());   // collective
        bsh_apply_mode = (n_nodes >= 2 or tight) ? "macrotask" : "tile";
        // tight: one orbital per task (memory, and required by the redistribute
        // below); loose/medium: a modest batch amortizes per-task overhead
        if (bsh_apply_mode == "macrotask") batch = tight ? 1 : 4;
        if (param.print_level() >= 2 and world.rank() == 0)
            print("BSH apply [auto]:", bsh_apply_mode, "(nodes:", n_nodes,
                  tight ? ", tight protocol)" : ")");
    }
    // pre-localize ONLY at tight protocol: the per-task gather serve-starves there and
    // the redistribute + local fetch collapse it; at loose/medium the move is a net
    // loss. Applies to auto and to explicit bsh_apply=macrotask.
    bool redistribute = (bsh_apply_mode == "macrotask") and tight;
    if (redistribute) batch = 1;   // one owner per task (explicit macrotask mode included)
    if (redistribute and param.print_level() >= 2 and world.rank() == 0)
        print("BSH apply: redistribute operand to single-owner batches (tight protocol)");
    if (bsh_apply_mode == "macrotask") return apply_bsh_macrotask(world, Vpsi, eps, param, batch, redistribute);
    if (bsh_apply_mode == "plain")     return apply_bsh_plain(world, Vpsi, eps, param);
    return apply_bsh_tiled(world, Vpsi, eps, param);
}

vecfuncT SCF::compute_residual(World& world, tensorT& occ, tensorT& fock,
                               const vecfuncT& psi, vecfuncT& Vpsi, double& err,
                               std::vector<double>* component_norms) {

    START_TIMER(world);
    PROFILE_MEMBER_FUNC(SCF);
    double trantol = vtol / std::min(30.0, double(psi.size()));
    int nmo = psi.size();

    tensorT eps(nmo);
    for (int i = 0; i < nmo; ++i) {
        eps(i) = std::min(-0.05, fock(i, i));
        fock(i, i) -= eps(i);
    }

    // Vpsi -= psi*fock, tiled over output columns: untiled transform() materializes all
    // nmo fpsi next to psi+Vpsi, ~3x orbital memory at tight thresh -- an OOM upstream
    // of the (memory-frugal) BSH apply. ntile fpsi live at once -> ~2x + one chunk;
    // a single chunk (identical path) for small systems. fock keeps the -eps shift
    // across chunks (restored after the loop).
    {
        const size_t ntile = bsh_tile_size(nmo, world.size());
        for (size_t ilo = 0; ilo < size_t(nmo); ilo += ntile) {
            size_t iend = std::min(ilo + ntile, size_t(nmo));
            vecfuncT fpsi = transform(world, psi,
                                      fock(_, Slice(long(ilo), long(iend) - 1)), trantol, true);
            for (size_t i = ilo; i < iend; ++i)
                Vpsi[i].gaxpy(1.0, fpsi[i - ilo], -1.0, false);
            world.gop.fence();
            fpsi.clear();   // free this chunk before building the next
        }
    }

    for (int i = 0; i < nmo; ++i) { // Undo the damage (after all chunks used the shift)
        fock(i, i) += eps(i);
    }

    std::vector<double> fac(nmo, -2.0);
    scale(world, Vpsi, fac);
    END_TIMER(world, "Compute residual stuff");

    vecfuncT new_psi = apply_bsh(world, Vpsi, eps, param);

    // Thought it was a bad idea to truncate *before* computing the residual
    // but simple tests suggest otherwise ... no more iterations and
    // reduced iteration time from truncating.

    START_TIMER(world);
    vecfuncT r = sub(world, psi, new_psi);
    std::vector<double> rnorm = function_residual_norms(world, r);
    MADNESS_CHECK_THROW(std::all_of(rnorm.begin(), rnorm.end(), [](double value) {
        return std::isfinite(value) && value >= 0.0;
    }), "invalid SCF function residual");
    if (component_norms) *component_norms = rnorm;
    if (world.rank() == 0 and (param.print_level() > 1))
        print("residuals", rnorm);
    double rms, maxval;
    vector_stats(rnorm, rms, maxval);
    err = maxval;
    if (world.rank() == 0 and (param.print_level() > 1))
        print("BSH residual: rms", rms, "   max", maxval);
    END_TIMER(world, "BSH residual");
    return r;
}

tensorT SCF::make_fock_matrix(World& world, const vecfuncT& psi,
                              const vecfuncT& Vpsi, const tensorT& occ, double& ekinetic) const {
    PROFILE_MEMBER_FUNC(SCF);
    START_TIMER(world);
    tensorT pe = matrix_inner(world, Vpsi, psi, true);
    END_TIMER(world, "PE matrix");

    std::shared_ptr<WorldDCPmapInterface<Key<3> > > oldpmap = FunctionDefaults<3>::get_pmap();
    vecfuncT psicopy = psi; // Functions are shallow copy so this is lightweight
    if (world.size() > 1) {
        START_TIMER(world);
        LoadBalanceDeux<3> lb(world);
        for (unsigned int i = 0; i < psi.size(); ++i) {
            lb.add_tree(psi[i], lbcost<double, 3>(1.0, 8.0), false);
        }
        world.gop.fence();
        END_TIMER(world, "KE compute loadbal");

        START_TIMER(world);
        std::shared_ptr<WorldDCPmapInterface<Key<3> > > newpmap = lb.load_balance(param.loadbalparts());
        FunctionDefaults<3>::set_pmap(newpmap);

        world.gop.fence();
        for (unsigned int i = 0; i < psi.size(); ++i) psicopy[i] = copy(psi[i], newpmap, false);
        world.gop.fence();
        END_TIMER(world, "KE redist");
    }

    START_TIMER(world);
    tensorT ke(psi.size(), psi.size());
    {
        distmatT k = kinetic_energy_matrix(world, psicopy);
        k.copy_to_replicated(ke); // !!!!!!!! ugh
    }
    END_TIMER(world, "KE matrix");

    psicopy.clear();
    if (world.size() > 1) {
        FunctionDefaults<3>::set_pmap(oldpmap); // ! DON'T FORGET !
    }

    START_TIMER(world);
    int nocc = occ.size();
    ekinetic = 0.0;
    for (int i = 0; i < nocc; ++i) {
        ekinetic += occ[i] * ke(i, i);
    }
    ke += pe;
    pe = tensorT();
    ke.gaxpy(0.5, transpose(ke), 0.5);
    END_TIMER(world, "Make fock matrix rest");
    return ke;
}

/// Compute the two-electron integrals over the provided set of orbitals

/// Returned is a *replicated* tensor of \f$(ij|kl)\f$ with \f$i>=j\f$
/// and \f$k>=l\f$.  The symmetry \f$(ij|kl)=(kl|ij)\f$ is enforced.
Tensor<double> SCF::twoint(World& world, const vecfuncT& psi) const {
    PROFILE_MEMBER_FUNC(SCF);
    double tol = FunctionDefaults<3>::get_thresh(); /// Important this is consistent with Coulomb
    reconstruct(world, psi);
    norm_tree(world, psi);

    // Efficient version would use mul_sparse vector interface
    vecfuncT pairs;
    for (unsigned int i = 0; i < psi.size(); ++i) {
        for (unsigned int j = 0; j <= i; ++j) {
            pairs.push_back(mul_sparse(psi[i], psi[j], tol, false));
        }
    }

    world.gop.fence();
    truncate(world, pairs);
    vecfuncT Vpairs = apply(world, *coulop, pairs);

    return matrix_inner(world, pairs, Vpairs, true);
}

/// compute the unitary transformation that diagonalizes the fock matrix

/// @param[in]  world   the world
/// @param[in]  overlap the overlap matrix of the orbitals
/// @param[inout]       fock    the fock matrix; diagonal upon exit
/// @param[out] evals   the orbital energies
/// @param[in]  occ     the occupation numbers
/// @param[in]  thresh_degenerate       threshold for orbitals being degenerate
/// @return             the unitary matrix U: U^T F U = evals
tensorT SCF::get_fock_transformation(World& world, const tensorT& overlap,
                                     tensorT& fock, tensorT& evals, const tensorT& occ,
                                     const double thresh_degenerate) const {
    PROFILE_MEMBER_FUNC(SCF);

    tensorT U;
    sygvp(world, fock, overlap, 1, U, evals);

    Localizer::undo_reordering(U, occ, evals);
    Localizer::undo_degenerate_rotations(U, evals, thresh_degenerate);

    world.gop.broadcast(U.ptr(), U.size(), 0);
    world.gop.broadcast(evals.ptr(), evals.size(), 0);

    fock = 0;
    for (unsigned int i = 0; i < evals.size(); ++i)
        fock(i, i) = evals(i);
    return U;
}

/// diagonalize the fock matrix, taking care of degenerate states

/// Vpsi is passed in to make sure orbitals and Vpsi are in phase
/// @param[in]  world   the world
/// @param[inout]       fock    the fock matrix (diagonal upon exit)
/// @param[inout]       psi             the orbitals
/// @param[inout]       Vpsi    the orbital times the potential
/// @param[out] evals   the orbital energies
/// @param[in]  occ             occupation numbers
/// @param[in]  thresh  threshold for rotation and truncation
/// @return             the unitary matrix U: U^T F U = evals
tensorT SCF::diag_fock_matrix(World& world, tensorT& fock, vecfuncT& psi,
                              vecfuncT& Vpsi, tensorT& evals, const tensorT& occ,
                              const double thresh) const {
    PROFILE_MEMBER_FUNC(SCF);

    START_TIMER(world);
    // compute the unitary transformation matrix U that diagonalizes
    // the fock matrix
    tensorT overlap = matrix_inner(world, psi, psi, true);
    tensorT U = get_fock_transformation(world, overlap, fock, evals, occ,
                                        thresh);

    //eliminate mixing between occ and unocc
    int nmo = U.dim(0);
    for (int i = 0; i < param.nalpha(); ++i) {
        //make virt orthog to occ without changing occ states
        for (int j = param.nalpha(); j < nmo; ++j) {
            U(j, i) = 0.0;
        }
    }

    // transform the orbitals and the orbitals times the potential
    Vpsi = transform(world, Vpsi, U, vtol / std::min(30.0, double(psi.size())), false);
    psi = transform(world, psi, U, FunctionDefaults<3>::get_thresh() / std::min(30.0, double(psi.size())),
                    true);
    truncate(world, Vpsi, vtol, false);
    truncate(world, psi);
    normalize(world, psi);

    END_TIMER(world, "Diagonalization rest");
    return U;
}

bool SCF::canonicalize_virtuals(World& world, tensorT& fock, vecfuncT& psi,
                                vecfuncT& Vpsi, const int nocc, const bool force) const {
    PROFILE_MEMBER_FUNC(SCF);
    const int nmo = psi.size();
    const int nv = nmo - nocc;
    if (nv <= 0) return false;

    const Slice v(nocc, nmo - 1);
    vecfuncT vmo(psi.begin() + nocc, psi.end());
    tensorT F_vv = copy(fock(v, v));
    tensorT S_vv = matrix_inner(world, vmo, vmo, true);

    tensorT U, evals;
    sygvp(world, F_vv, S_vv, 1, U, evals);
    world.gop.broadcast(U.ptr(), U.size(), 0);
    world.gop.broadcast(evals.ptr(), evals.size(), 0);

    // Fix each column's sign (largest element positive): sygvp's signs are
    // arbitrary, and a sign-flipped virtual is inconsistent with the KAIN history.
    for (int k = 0; k < nv; ++k) {
        int imax = 0;
        for (int i = 1; i < nv; ++i)
            if (std::abs(U(i, k)) > std::abs(U(imax, k))) imax = i;
        if (U(imax, k) < 0.0)
            for (int i = 0; i < nv; ++i) U(i, k) = -U(i, k);
    }

    // A near-identity rotation would only churn the KAIN history; the residual
    // off-diagonal F_vv is carried as Lagrange coupling in the residual, as for
    // the localized occupieds.
    double offdiag = 0.0;
    for (int i = 0; i < nv; ++i)
        for (int j = 0; j < nv; ++j)
            if (i != j) offdiag = std::max(offdiag, std::abs(U(i, j)));
    if (offdiag <= 0.01 and not force) {
        if (world.rank() == 0 && param.print_level() >= 3)
            printf("  canonicalize virtuals: skipped (max offdiag %.1e)\n", offdiag);
        return false;
    }
    if (world.rank() == 0 && param.print_level() >= 3)
        printf("  canonicalize virtuals: rotated (max offdiag %.1e)\n", offdiag);

    // Rotating Vpsi with the same U is exact only because the exchange operator
    // sums over occupied orbitals: a rotation within the virtual space leaves it
    // unchanged.
    MADNESS_CHECK_THROW(Vpsi.empty() || Vpsi.size() == psi.size(),
                       "virtual preparation: inconsistent potential products");
    vecfuncT vVpsi;
    const double scale = std::min(30.0, double(nmo));
    if (!Vpsi.empty()) {
        vVpsi.assign(Vpsi.begin() + nocc, Vpsi.end());
        vVpsi = transform(world, vVpsi, U, vtol / scale, false);
        truncate(world, vVpsi, vtol, false);
    }
    vmo = transform(world, vmo, U, FunctionDefaults<3>::get_thresh() / scale, true);
    truncate(world, vmo);
    normalize(world, vmo);
    for (int k = 0; k < nv; ++k) {
        psi[nocc + k] = vmo[k];
        if (!Vpsi.empty()) Vpsi[nocc + k] = vVpsi[k];
    }

    // rotate the occupied-virtual coupling along: the final diagonalization
    // in solve() reads it
    if (nocc > 0) {
        const Slice o(0, nocc - 1);
        const tensorT F_ov = inner(copy(fock(o, v)), U);
        fock(o, v) = F_ov;
        fock(v, o) = transpose(F_ov);
    }
    for (int i = 0; i < nv; ++i)
        for (int j = 0; j < nv; ++j)
            fock(nocc + i, nocc + j) = (i == j) ? evals(i) : 0.0;

    return true;
}

void SCF::loadbal(World& world, functionT& arho, functionT& brho,
                  functionT& arho_old, functionT& brho_old, subspaceT& subspace) {
    if (world.size() == 1)
        return;

    LoadBalanceDeux<3> lb(world);
    real_function_3d vnuc;
    if (molecule.parameters.psp_calc()) {
        vnuc = gthpseudopotential->vlocalpot();
    } else if (molecule.parameters.pure_ae()) {
        vnuc = potentialmanager->vnuclear();
    } else {
        vnuc = potentialmanager->vnuclear();
        vnuc = vnuc + gthpseudopotential->vlocalpot();
    }
    lb.add_tree(vnuc, lbcost<double, 3>(param.vnucextra() * 1.0, param.vnucextra() * 8.0),
                false);
    lb.add_tree(arho, lbcost<double, 3>(1.0, 8.0), false);
    for (unsigned int i = 0; i < amo.size(); ++i) {
        lb.add_tree(amo[i], lbcost<double, 3>(1.0, 8.0), false);
    }
    if (param.nbeta() && !param.spin_restricted()) {
        lb.add_tree(brho, lbcost<double, 3>(1.0, 8.0), false);
        for (unsigned int i = 0; i < bmo.size(); ++i) {
            lb.add_tree(bmo[i], lbcost<double, 3>(1.0, 8.0), false);
        }
    }
    world.gop.fence();

    FunctionDefaults<3>::redistribute(world, lb.load_balance(
            param.loadbalparts())); // 6.0 needs retuning after param.vnucextra

    world.gop.fence();
}

void SCF::rotate_subspace(World& world, const tensorT& U, subspaceT& subspace,
                          int lo, int nfunc, double trantol) const {
    PROFILE_MEMBER_FUNC(SCF);
    for (unsigned int iter = 0; iter < subspace.size(); ++iter) {
        vecfuncT& v = subspace[iter].first;
        vecfuncT& r = subspace[iter].second;
        vecfuncT vnew = transform(world, vecfuncT(&v[lo], &v[lo + nfunc]), U, trantol, false);
        vecfuncT rnew = transform(world, vecfuncT(&r[lo], &r[lo + nfunc]), U, trantol, false);
        world.gop.fence();
        for (int i = 0; i < nfunc; i++) {
            v[i] = vnew[i];
            r[i] = rnew[i];
        }
    }
    world.gop.fence();
}

void SCF::rotate_subspace(World& world, const distmatT& dUT, subspaceT& subspace,
                          int lo, int nfunc, double trantol) const {
    PROFILE_MEMBER_FUNC(SCF);
    for (unsigned int iter = 0; iter < subspace.size(); ++iter) {
        vecfuncT& v = subspace[iter].first;
        vecfuncT& r = subspace[iter].second;
        vecfuncT vnew = transform(world, vecfuncT(&v[lo], &v[lo + nfunc]), dUT, false);
        vecfuncT rnew = transform(world, vecfuncT(&r[lo], &r[lo + nfunc]), dUT, false);
        world.gop.fence();
        for (int i = 0; i < nfunc; i++) {
            v[i] = vnew[i];
            r[i] = rnew[i];
        }
    }
    world.gop.fence();
}

void SCF::solve_virtuals(World& world) {
    PROFILE_MEMBER_FUNC(SCF);
    solve_virtuals_impl(world, nullptr);
}

iteration::Decision SCF::solve_virtuals(World& world, const IterationControl& control) {
    PROFILE_MEMBER_FUNC(SCF);
    MADNESS_CHECK_THROW(param.freeze_occupied(), "shared virtual solve requires freeze_occupied");
    validate_iteration_control(control, "virtuals");
    MADNESS_CHECK_THROW(amo.size() == std::size_t(param.nmo_alpha()) &&
                       aeps.size() == static_cast<long>(amo.size()) &&
                       aocc.size() == static_cast<long>(amo.size()) &&
                       (!param.have_beta() || (bmo.size() == std::size_t(param.nmo_beta()) &&
                                              beps.size() == static_cast<long>(bmo.size()) &&
                                              bocc.size() == static_cast<long>(bmo.size()))),
                       "shared virtual solve requires complete spin membership, energies and occupations");
    MADNESS_CHECK_THROW(param.nalpha() >= 0 && amo.size() >= std::size_t(param.nalpha()) &&
                       (!param.have_beta() || (param.nbeta() >= 0 && bmo.size() >= std::size_t(param.nbeta()))) &&
                       (amo.size() > std::size_t(param.nalpha()) ||
                        (param.have_beta() && bmo.size() > std::size_t(param.nbeta()))),
                       "shared virtual solve requires a nonempty active virtual span");
    return solve_virtuals_impl(world, &control).value();
}

std::optional<iteration::Decision> SCF::solve_virtuals_impl(World& world, const IterationControl* control) {
    MADNESS_CHECK_THROW(control || param.maxiter() >= 0, "SCF maxiter must be nonnegative");
    last_calculation_outcome = CalculationOutcome{false, "iteration_limit"};
    // Keep the fixed occupied source's threshold for the existing frozen-
    // occupied prerequisite. Invalid dconv prevents the combined bundle from
    // claiming completion until every virtual has passed. No archive fields
    // are added; final qualification always requires both stamps.
    converged_for_dconv = 1.e10;
    const double dconv = std::max(FunctionDefaults<3>::get_thresh(), param.dconv());
    const int nocca = param.nalpha(), noccb = param.nbeta();
    const int nva = int(amo.size()) - nocca;
    const int nvb = param.have_beta() ? int(bmo.size()) - noccb : 0;
    MADNESS_CHECK_THROW(nva >= 0 and nvb >= 0, "freeze_occupied: fewer orbitals than occupied");
    MADNESS_CHECK_THROW(nva > 0 or nvb > 0, "freeze_occupied: no virtuals to iterate");
    if (world.rank() == 0 and param.print_level() > 1)
        printf("\nfreeze_occupied: iterating %d alpha and %d beta virtuals in the fixed mean field\n", nva, nvb);

    // the input occupations override the archive's, as in solve()
    apply_explicit_occupations(world);

    // Nuclear and Coulomb potentials of the occupied density, once. XC and
    // exchange are added per call by apply_potential, which takes the occupied
    // orbitals from this object rather than from its argument.
    START_TIMER(world);
    functionT arho = make_density(world, aocc, amo), brho;
    if (param.nbeta()) brho = param.spin_restricted() ? arho : make_density(world, bocc, bmo);
    else brho = functionT(world);
    functionT rho = arho + brho;
    rho.truncate();
    real_function_3d vnuc;
    if (molecule.parameters.psp_calc()) {
        vnuc = gthpseudopotential->vlocalpot();
    } else if (molecule.parameters.pure_ae()) {
        vnuc = potentialmanager->vnuclear();
    } else {
        vnuc = potentialmanager->vnuclear() + gthpseudopotential->vlocalpot();
    }
    functionT vcoul = apply(*coulop, rho);
    functionT vlocal = vcoul + vnuc;
    if (param.pcm_data() != "none") vlocal += pcm.compute_pcm_potential(vcoul);
    vcoul.clear(false);
    rho.clear(false);
    vlocal.truncate();
    END_TIMER(world, "frozen potential");

    struct VirtualBlock {
        vecfuncT& mo;
        tensorT& eps;
        int nocc, ispin;
        const char* spin;
        subspaceT subspace;
        tensorT Q;
        vecfuncT functions, residual;
        std::vector<double> residual_norms;
        double maximum = 0.0;
    };
    std::vector<VirtualBlock> blocks;
    if (nva > 0) blocks.push_back({amo, aeps, nocca, 0, "alpha", {}, {}, {}, {}, {}, 0.0});
    if (nvb > 0) blocks.push_back({bmo, beps, noccb, 1, "beta", {}, {}, {}, {}, {}, 0.0});
    // Native/guess spectra can be overlapping tensor views. Never let writing
    // one spin's virtual expectations overwrite the other spin or source.
    for (auto& block : blocks) block.eps = copy(block.eps);
    auto evaluate = [&](VirtualBlock& block, int iter) {
        const int nv = int(block.mo.size()) - block.nocc;
        tensorT occ_v(nv); // zero occupation: fixed occupieds define the field
        block.functions = vecfuncT(block.mo.begin() + block.nocc, block.mo.end());
        double exc = 0.0, enl = 0.0, ekin = 0.0;
        vecfuncT potential = apply_potential(world, occ_v, block.functions, vlocal, exc, enl, block.ispin);
        tensorT fock = make_fock_matrix(world, block.functions, potential, occ_v, ekin);
        if (canonicalize_virtuals(world, fock, block.functions, potential, 0)) {
            // Rotation truncates and normalizes; assess the resulting functions.
            potential = apply_potential(world, occ_v, block.functions, vlocal, exc, enl, block.ispin);
            fock = make_fock_matrix(world, block.functions, potential, occ_v, ekin);
        }
        for (int i = 0; i < nv; ++i) {
            block.mo[block.nocc + i] = block.functions[i];
            block.eps[block.nocc + i] = fock(i, i);
        }
        block.residual = compute_residual(world, occ_v, fock, block.functions, potential,
                                         block.maximum, control ? &block.residual_norms : nullptr);
        world.gop.broadcast(block.maximum, 0);
        if (world.rank() == 0 && param.print_level() > 1)
            printf("  %s virtuals iteration %d: max residual %.2e\n", block.spin, iter, block.maximum);
    };
    auto update = [&](VirtualBlock& block) {
        const int nv = int(block.functions.size());
        compress(world, block.functions, false);
        compress(world, block.residual, false);
        world.gop.fence();
        const tensorT c = kain_solve(world, block.functions, block.residual, block.subspace, block.Q);
        vecfuncT next = kain_combine(world, block.subspace, c, 0, nv);
        kain_trim(block.subspace, block.Q);
        do_step_restriction(world, block.functions, next, block.spin);
        // Normalization inside orthonormalize mutates Function implementations.
        // Detach this workspace so the fixed mean field keeps its exact source.
        vecfuncT all = copy(world, vecfuncT(block.mo.begin(), block.mo.begin() + block.nocc));
        all.insert(all.end(), next.begin(), next.end());
        orthonormalize(world, all, block.nocc);
        for (int i = 0; i < nv; ++i) block.mo[block.nocc + i] = all[block.nocc + i];
    };

    bool converged_all = true;
    std::optional<iteration::Decision> decision;
    if (control) {
        for (int iter = 0; ; ++iter) {
            iteration::ElapsedTimer<> iteration_timer;
            iteration::IterationTiming timing;
            std::vector<iteration::ComponentEvidence> components;
            for (auto& block : blocks) {
                evaluate(block, iter);
                const auto norms = norm2s(world, block.functions);
                MADNESS_CHECK_THROW(norms.size() == block.residual_norms.size(), "virtual residual membership mismatch");
                for (std::size_t i = 0; i < norms.size(); ++i)
                    components.push_back({std::string(block.spin) + "/" + std::to_string(block.nocc + i),
                                          block.residual_norms[i], norms[i]});
            }
            if (!param.have_beta() && param.nbeta() > 0) bmo = amo;
            iteration::StateMetrics state{"virtuals", {}, {}};
            state.metrics[iteration::Metric::bsh_residual] = iteration::maximum_residual(std::move(components));
            for (const auto metric : {iteration::Metric::density_change, iteration::Metric::energy_change,
                                      iteration::Metric::kinetic_change})
                state.metrics[metric] = iteration::MetricValue::not_applicable("fixed_occupied_reference");
            const bool valid = state.metrics.at(iteration::Metric::bsh_residual).status == iteration::Availability::measured;
            MADNESS_CHECK_THROW(valid, "invalid shared SCF virtual measurement");
            const iteration::IterationMetrics metrics{{control->task.task_id,
                control->settings.protocol, std::size_t(iter), control->task.context_id}, {std::move(state)}};
            const iteration::Progress progress{std::size_t(iter), control->previous_updates + std::size_t(iter), valid};
            decision = iteration::decide(control->settings, control->task, progress, metrics, control->final_protocol);
            if (decision->action != iteration::Action::update)
                last_calculation_outcome = CalculationOutcome{decision->action == iteration::Action::complete, decision->reason};
            timing.steps.emplace_back("prepare/evaluate/decide", iteration_timer.lap());
            if (control->observer) control->observer(world, *this, metrics, *decision, progress);
            timing.steps.emplace_back("checkpoint/report", iteration_timer.lap());
            if (decision->action == iteration::Action::update) {
                for (auto& block : blocks) update(block);
                timing.steps.emplace_back("advance", iteration_timer.lap());
            }
            timing.seconds = iteration_timer.seconds();
            if (control->timing_observer) control->timing_observer(metrics.info, timing);
            if (world.rank() == 0 && iteration::prints(iteration::verbosity(param.print_level()), iteration::needed::iteration_timing))
                iteration::write_iteration_timing(std::cout, "SCF", metrics.info, timing);
            if (decision->action != iteration::Action::update) break;
        }
        converged_all = decision->reason == "final_criteria_met" || decision->reason == "intermediate_criteria_met";
    } else {
        // Preserve the public legacy schedule until the coordinated input and
        // native-restart cutover. Both schedules use the same numerical work.
        for (auto& block : blocks) {
            bool converged = false;
            for (int iter = 0; iter <= param.maxiter(); ++iter) {
                evaluate(block, iter);
                if (block.maximum < 5.0 * dconv) { converged = true; break; }
                if (iter == param.maxiter()) break;
                update(block);
            }
            converged_all = converged_all && converged;
            // The legacy schedule solves one spin at a time. Its completed
            // KAIN history must not remain resident during the next spin.
            block.subspace.clear();
            block.Q = tensorT();
            block.functions.clear();
            block.residual.clear();
            block.residual_norms.clear();
        }
        if (!param.have_beta() && param.nbeta() > 0) bmo = amo;
        if (converged_all) {
            last_calculation_outcome = CalculationOutcome{true, "converged"};
            converged_for_thresh = FunctionDefaults<3>::get_thresh();
            converged_for_dconv = dconv;
        }
    }
    if (world.rank() == 0 and param.print_level() > 1) {
        if (converged_all) print("\nConverged!\n");
        // the occupied entries of aeps/beps are the archive's, in its gauge
        if (nva > 0) {
            print("alpha virtual eigenvalues");
            print(aeps(Slice(nocca, -1)));
        }
        if (nvb > 0) {
            print("beta virtual eigenvalues");
            print(beps(Slice(noccb, -1)));
        }
        if (current_energy < 1.e9) printf("\ntotal energy of the occupied orbitals (from the archive) %20.12f\n", current_energy);
    }
    return decision;
}


tensorT SCF::kain_solve(World& world, const vecfuncT& vm, const vecfuncT& rm,
                        subspaceT& subspace, tensorT& Q) const {
    PROFILE_MEMBER_FUNC(SCF);
    START_TIMER(world);
    tensorT c;
    while (true) {
        subspace.push_back(pairvecfuncT(vm, rm));
        const int m = subspace.size();
        tensorT ms(m);
        tensorT sm(m);
        for (int s = 0; s < m; ++s) {
            const vecfuncT& vs = subspace[s].first;
            const vecfuncT& rs = subspace[s].second;
            for (unsigned int i = 0; i < vm.size(); ++i) {
                ms[s] += vm[i].inner_local(rs[i]);
                sm[s] += vs[i].inner_local(rm[i]);
            }
        }
        world.gop.sum(ms.ptr(), m);
        world.gop.sum(sm.ptr(), m);
        tensorT newQ(m, m);
        if (m > 1)
            newQ(Slice(0, -2), Slice(0, -2)) = Q;
        newQ(m - 1, _) = ms;
        newQ(_, m - 1) = sm;
        Q = newQ;

        double rcond = 1e-12;
        bool restart = false;
        while (true) {
            c = KAIN(Q, rcond);
            if (world.rank() == 0 and (param.print_level() > 3)) print("kain c:", c);
            if (c.absmax() < 3.0) {
                break;
            } else if (rcond < 0.01) {
                if (world.rank() == 0 and (param.print_level() > 3))
                    print("Increasing subspace singular value threshold ", c[m - 1], rcond);
                rcond *= 100;
            } else {
                if (world.rank() == 0 and (param.print_level() > 3)) print("Restarting KAIN due to subspace malfunction");
                Q = tensorT();
                subspace.clear();
                restart = true;
                break;
            }
        }
        if (not restart) break;
    }
    END_TIMER(world, "Update subspace stuff");
    world.gop.broadcast_serializable(c, 0); // make sure everyone has same data
    if (world.rank() == 0 and (param.print_level() > 3)) {
        print("Subspace solution", c);
    }
    return c;
}


vecfuncT SCF::kain_combine(World& world, const subspaceT& subspace, const tensorT& c,
                           const size_t lo, const size_t n) const {
    PROFILE_MEMBER_FUNC(SCF);
    vecfuncT mo_new = zero_functions_compressed<double, 3>(world, n, false);
    world.gop.fence();
    for (size_t m = 0; m < subspace.size(); ++m) {
        const vecfuncT& vm = subspace[m].first;
        const vecfuncT& rm = subspace[m].second;
        const vecfuncT vms(vm.begin() + lo, vm.begin() + lo + n);
        const vecfuncT rms(rm.begin() + lo, rm.begin() + lo + n);
        gaxpy(world, 1.0, mo_new, c(m), vms, false);
        gaxpy(world, 1.0, mo_new, -c(m), rms, false);
    }
    world.gop.fence();
    return mo_new;
}


void SCF::kain_trim(subspaceT& subspace, tensorT& Q) const {
    if (param.maxsub() <= 1) {
        subspace.clear();
    } else if (subspace.size() == size_t(param.maxsub())) {
        subspace.erase(subspace.begin());
        Q = Q(Slice(1, -1), Slice(1, -1));
    }
}


void SCF::update_subspace(World& world, const OrbitalResidual& residual,
                          subspaceT& subspace, tensorT& Q) {
    PROFILE_MEMBER_FUNC(SCF);
    vecfuncT vm = amo;
    if (param.have_beta()) vm.insert(vm.end(), bmo.begin(), bmo.end());
    MADNESS_CHECK_THROW(residual.functions.size() == vm.size(),
                       "SCF advancement requires the current orbital residual");
    vecfuncT rm = residual.functions;
    START_TIMER(world);
    compress(world, vm, false);
    compress(world, rm, false);
    world.gop.fence();
    END_TIMER(world, "Update subspace compress");

    const tensorT c = kain_solve(world, vm, rm, subspace, Q);

    START_TIMER(world);
    vecfuncT amo_new = kain_combine(world, subspace, c, 0, amo.size());
    vecfuncT bmo_new;   // in a spin-restricted run bmo mirrors amo and is not in the subspace
    if (param.have_beta()) bmo_new = kain_combine(world, subspace, c, amo.size(), bmo.size());
    END_TIMER(world, "Subspace transform");
    kain_trim(subspace, Q);

    do_step_restriction(world, amo, amo_new, "alpha");
    orthonormalize(world, amo_new, param.nalpha());
    amo = amo_new;

    if (!param.spin_restricted() && param.nbeta() != 0) {
        do_step_restriction(world, bmo, bmo_new, "beta");
        orthonormalize(world, bmo_new, param.nbeta());
        bmo = bmo_new;
    } else if (param.nbeta()>0) {
        bmo = amo;
    }
}

/// perform step restriction following the KAIN solver

/// Limit maximum step size to make convergence more robust
/// @param[in]          world   the world
/// @param[in]          mo              vector of orbitals from previous iteration
/// @param[inout]       new_mo  vector of orbitals from the KAIN solver
/// @param[in]          spin    "alpha" or "beta" for user information
/// @return                     max residual
double SCF::do_step_restriction(World& world, const vecfuncT& mo, vecfuncT& mo_new,
                                std::string spin) const {
    PROFILE_MEMBER_FUNC(SCF);
    std::vector<double> anorm = norm2s(world, sub(world, mo, mo_new));
    int nres = 0;
    for (unsigned int i = 0; i < mo.size(); ++i) {
        if (anorm[i] > param.maxrotn()) {
            double s = param.maxrotn() / anorm[i];
            ++nres;
            if (world.rank() == 0) {
                if (nres == 1 and (param.print_level() > 2))
                    printf("  restricting step for %s orbitals:", spin.c_str());
                printf(" %d", i);
            }
            mo_new[i].gaxpy(s, mo[i], 1.0 - s, false);
        }
    }
    if (nres > 0 && world.rank() == 0 and (param.print_level() > 1))
        printf("\n");

    world.gop.fence();
    double rms, maxval;
    vector_stats(anorm, rms, maxval);
    if (world.rank() == 0 and (param.print_level() > 2))
        print("Norm of vector changes", spin, ": rms", rms, "   max", maxval);
    return maxval;
}

/// orthonormalize the vectors (symmetric in occupied spaced, gramm-schmidt for virt to occ)

/// @param[in]          world   the world
/// @param[inout]       amo_new the vectors to be orthonormalized
void SCF::orthonormalize(World& world, vecfuncT& amo_new, int nocc) const {
    PROFILE_MEMBER_FUNC(SCF);
    START_TIMER(world);
    double trantol = vtol / std::min(30.0, double(amo_new.size()));
    normalize(world, amo_new);
    double maxq;
    do {
        tensorT Q = Q2(matrix_inner(world, amo_new, amo_new)); // Q3(matrix_inner(world, amo_new, amo_new))
        maxq = 0.0;
        for (int j = 1; j < Q.dim(0); j++)
            for (int i = 0; i < j; i++)
                maxq = std::max(std::abs(Q(j, i)), maxq);

        Q.screen(trantol); // Is this really needed? Just for speed.

        //make virt orthog to occ without changing occ states --- ASSUMES symmetric form for Q2
        for (int j = nocc; j < Q.dim(0); ++j) {
            for (int i = 0; i < nocc; ++i) {
                Q(j, i) = 0.0;
                Q(i, j) *= 2.0;
            }
        }

        amo_new = transform(world, amo_new,
                            Q, trantol, true);
        truncate(world, amo_new);
        if (world.rank() == 0 and (param.print_level() > 3)) print("ORTHOG2a: maxq trantol", maxq, trantol);
        //print(Q);

    } while (maxq > 0.01);
    normalize(world, amo_new);

    END_TIMER(world, "Orthonormalize");

}

/// orthonormalize the vectors ignoring occupied/virtual distinctions

/// @param[in]          world   the world
/// @param[inout]       amo_new the vectors to be orthonormalized
void SCF::orthonormalize(World& world, vecfuncT& amo_new) const {
    PROFILE_MEMBER_FUNC(SCF);
    START_TIMER(world);
    double trantol = vtol / std::min(30.0, double(amo.size()));
    normalize(world, amo_new);
    double maxq;
    do {
        tensorT Q = Q2(matrix_inner(world, amo_new, amo_new)); // Q3(matrix_inner(world, amo_new, amo_new))
        maxq = 0.0;
        for (int j = 1; j < Q.dim(0); j++)
            for (int i = 0; i < j; i++)
                maxq = std::max(std::abs(Q(j, i)), maxq);

        //Q.screen(trantol); // ???? Is this really needed?
        amo_new = transform(world, amo_new,
                            Q, trantol, true);
        truncate(world, amo_new);
        if (world.rank() == 0 and (param.print_level() > 3)) print("ORTHOG2b: maxq trantol", maxq, trantol);
        //print(Q);

    } while (maxq > 0.01);
    normalize(world, amo_new);
    END_TIMER(world, "Orthonormalize");
}


iteration::ModelMetrics SCF::iteration_model() const {
    using namespace iteration;
    MADNESS_CHECK_THROW(restart_representation == Representation::mo,
                       "shared SCF metrics do not describe a regularized solve");
    // Unwritten targets follow the legacy rule at every level, the final one
    // included: with tau the level's threshold and D = max(tau, 1e-4) (the old
    // dconv default), BSH residual 5 * D and density change max(5, natom) * D.
    // These are interim defaults that reproduce the old SCF engine check, which
    // required only those two changes and never the energy change. Energy and kinetic change are
    // measured and reported, and are criteria only when the input writes them.
    // A written target is judged as written: raised to the floor (the same
    // factor times tau) at an intermediate level, kept at the final level.
    constexpr double legacy_dconv = 1e-4;
    const ModelMetric residual{Support::supported, true, legacy_dconv, LimitRule::plain, {}, true};
    if (param.freeze_occupied())
        return {{Metric::bsh_residual, residual},
                {Metric::density_change, {Support::not_applicable, false, {}, LimitRule::plain, {}}},
                {Metric::energy_change, {Support::not_applicable, false, {}, LimitRule::plain, {}}},
                {Metric::kinetic_change, {Support::not_applicable, false, {}, LimitRule::plain, {}}}};
    const double density_factor = std::max(shared_floor_factor, double(molecule.natom()));
    return {{Metric::bsh_residual, residual},
            {Metric::density_change, {Support::supported, true, legacy_dconv, LimitRule::plain, density_factor, true}},
            {Metric::energy_change, {Support::supported, false, 1e-5, LimitRule::plain, {}}},
            {Metric::kinetic_change, {Support::supported, false, 1e-5, LimitRule::plain, {}}}};
}

std::map<iteration::Metric, std::string> SCF::iteration_metric_set() {
    using iteration::Metric;
    return {{Metric::bsh_residual, "scf.bsh.v1"}, {Metric::density_change, "scf.density.v1"},
            {Metric::energy_change, "scf.energy.v1"}, {Metric::kinetic_change, "scf.kinetic.v1"}};
}

nlohmann::json SCF::iteration_metric_definitions() {
    using iteration::Metric;
    json definitions;
    for (const auto& [metric, id] : iteration_metric_set()) {
        const bool residual = metric == Metric::bsh_residual;
        const bool density = metric == Metric::density_change;
        const bool kinetic = metric == Metric::kinetic_change;
        definitions[id] = {
            {"metric", iteration::metric_name(metric)},
            {"meaning", residual ? "raw orbital fixed-point residual before KAIN and restriction"
                : density ? "L2 change of each physical spin density"
                : kinetic ? "absolute change of physical occupied kinetic energy"
                          : "absolute change of total electronic plus nuclear energy"},
            {"units", residual ? "dimensionless" : density ? "a0^(-3/2)" : "hartree"},
            {"fields", residual ? json{"all iterated alpha and beta orbitals; excludes fixed occupied orbitals"}
                : density ? json{"physical alpha density", "physical beta density"}
                : kinetic ? json{"occupied orbitals, both spins"} : json{"SCF total energy"}},
            {"weights", residual ? "none" : "physical occupations and spin multiplicities"},
            {"normalization", "none"},
            {"reduction", residual || density ? "maximum" : "absolute scalar difference"},
            {"comparison", residual ? "none" : "preceding comparable prepared iteration"},
            {"scale", residual ? "maximum current orbital L2 norm"
                : density ? "maximum spin-density L2 norm across current and previous states"
                          : "maximum absolute physical quantity across current and previous states"}};
    }
    return definitions;
}

iteration::IterationMetrics SCF::measure_iteration(World& world, const OrbitalEvaluation& state,
    const OrbitalResidual& residual, const iteration::IterationInfo& info,
    const std::optional<OrbitalComparison>& previous) const {
    using namespace iteration;
    StateMetrics ground;
    ground.id = "ground";
    std::vector<ComponentEvidence> components;
    auto block = [&](const char* spin, const vecfuncT& functions) {
        const auto norms = norm2s(world, functions);
        const auto& residuals = residual.components.at(spin);
        MADNESS_CHECK_THROW(norms.size() == residuals.size(), "SCF residual block does not match orbitals");
        for (std::size_t i = 0; i < norms.size(); ++i)
            components.push_back({std::string(spin) + "/" + std::to_string(i), residuals[i], norms[i]});
    };
    block("alpha", amo);
    if (param.have_beta()) block("beta", bmo);
    ground.metrics[Metric::bsh_residual] = maximum_residual(std::move(components));
    const bool comparable = previous && previous->info.task_id == info.task_id &&
        previous->info.context_id == info.context_id && previous->info.protocol == info.protocol &&
        previous->info.iteration < info.iteration;
    std::optional<Comparison> comparison;
    if (comparable) comparison = Comparison{previous->info.task_id,
                                           previous->info.protocol, previous->info.iteration, "ground"};
    auto field = [&](const functionT& current, const functionT* old) {
        FieldNorms value{current.norm2(), {}, {}};
        if (old) { value.previous = old->norm2(); value.change = (current - *old).norm2(); }
        return value;
    };
    ground.metrics[Metric::density_change] = maximum_field_change({
        field(state.alpha_density, comparable ? &previous->alpha_density : nullptr),
        field(state.beta_density, comparable ? &previous->beta_density : nullptr)}, comparison);
    ground.metrics[Metric::energy_change] = scalar_change(state.energy,
        comparable ? std::optional<double>(previous->energy) : std::nullopt, comparison);
    ground.metrics[Metric::kinetic_change] = scalar_change(state.kinetic,
        comparable ? std::optional<double>(previous->kinetic) : std::nullopt, comparison);
    return {info, {std::move(ground)}};
}

void SCF::validate_progress_controls() const {
    const auto targets = requested_targets(param);
    validate_progress_configuration(param.get<int>("progress.window"),
        param.get<double>("progress.minimum_relative_improvement"),
        param.is_user_defined("progress.minimum_relative_improvement"), !targets.empty());
}

// For given protocol, solve the DFT/HF/response equations
json SCF::fock_record(double thresh, int k) const {
    const auto level = std::string("thresh: ") + std::to_string(thresh) + " k: " + std::to_string(k);
    json fock{{"focka", tensor_to_json(last_fock_alpha)}};
    if (!param.spin_restricted() && param.nbeta() != 0) fock["fockb"] = tensor_to_json(last_fock_beta);
    return {{level, fock}};
}

void SCF::solve(World& world, std::optional<int> iteration_cap) {
    PROFILE_MEMBER_FUNC(SCF);
    solve_impl(world, iteration_cap, nullptr);
}

iteration::Decision SCF::solve(World& world, const IterationControl& control) {
    PROFILE_MEMBER_FUNC(SCF);
    MADNESS_CHECK_THROW(!param.freeze_occupied(), "use solve_virtuals for shared frozen-occupied SCF");
    validate_iteration_control(control, "ground");
    return solve_impl(world, {}, &control).value();
}

void SCF::validate_iteration_control(const IterationControl& control, const std::string& subject) const {
    const auto protocol = iteration::Protocol{FunctionDefaults<3>::get_thresh(), FunctionDefaults<3>::get_k()};
    const auto requested = param.protocol();
    const bool extra_virtuals = param.nmo_alpha() > param.nalpha() + param.nvalpha() ||
        (param.have_beta() && param.nmo_beta() > param.nbeta() + param.nvbeta());
    MADNESS_CHECK_THROW(!control.preparing_virtuals || (extra_virtuals && !control.final_protocol),
                       "SCF preparation requires an extra virtual bundle and intermediate control");
    MADNESS_CHECK_THROW(!requested.empty() &&
                       std::find(requested.begin(), requested.end(), protocol.thresh) != requested.end() &&
                       control.settings.protocol == protocol &&
                       control.final_protocol == (protocol.thresh == requested.back() && !control.preparing_virtuals),
                       "SCF shared settings do not match the current or final requested protocol");
    MADNESS_CHECK_THROW(!checkpoint_observer, "SCF shared and legacy checkpoint observers cannot coexist");
    MADNESS_CHECK_THROW(control.task.states == std::vector<std::string>{subject},
                       "SCF shared task has the wrong subject");
    MADNESS_CHECK_THROW(control.settings.max_updates < std::size_t(std::numeric_limits<int>::max()) &&
                       control.previous_updates <= std::numeric_limits<std::size_t>::max() - control.settings.max_updates,
                       "SCF iteration allowance or accumulated count exceeds supported range");
    // Validate caller-resolved settings before numerical work. No defaults or
    // legacy criterion selection may silently replace this explicit contract.
    const auto model = iteration_model();
    for (const auto& criterion : control.settings.criteria) {
        MADNESS_CHECK_THROW(model.contains(criterion.metric) &&
                           model.at(criterion.metric).support == iteration::Support::supported &&
                           criterion.rule == model.at(criterion.metric).rule &&
                           iteration::finite_nonnegative(criterion.effective), "invalid shared SCF criterion");
    }
    const iteration::IterationMetrics initial{{control.task.task_id,
        protocol, 0, control.task.context_id}, {{subject, {}, {}}}};
    MADNESS_CHECK_THROW(iteration::assess(control.settings, control.task, initial).valid,
                       "invalid shared SCF iteration identity");
}

std::optional<iteration::Decision> SCF::solve_impl(World& world, std::optional<int> iteration_cap,
                                                 const IterationControl* control) {
    last_calculation_outcome = CalculationOutcome{false, "iteration_limit"};
    converged_for_thresh = converged_for_dconv = 1.e10;
    apply_explicit_occupations(world);
    const double dconv = std::max(FunctionDefaults<3>::get_thresh(), param.dconv());
    const double trantol = vtol / std::min(30.0, double(amo.size()));
    functionT arho_old, brho_old;
    double previous_energy = 0.0, previous_kinetic = 0.0;
    FunctionResidualBlocks previous_kinetic_diagonal;
    subspaceT subspace;
    tensorT Q;
    last_fock_alpha = last_fock_beta = tensorT();
    const auto explicit_targets = checkpoint_observer ? requested_targets(param) : json::object();
    const bool collect_kinetic = checkpoint_observer || explicit_targets.contains("absolute_kinetic_trace_change");
    const auto decider = param.get<bool>(convergence::use_default_criteria_key)
        ? convergence::Decider::engine_check : convergence::Decider::requested_criteria;
    if (!control) validate_progress_controls();
    const int progress_window = param.get<int>("progress.window");
    const double progress_improvement = param.get<double>("progress.minimum_relative_improvement");
    const auto supplied_protocol = param.protocol();
    const auto protocol_level = std::find(supplied_protocol.begin(), supplied_protocol.end(), FunctionDefaults<3>::get_thresh());
    const bool has_next_supplied_protocol_level = protocol_level != supplied_protocol.end() && std::next(protocol_level) != supplied_protocol.end();
    json progress_history = json::array();
    MADNESS_CHECK_THROW(!iteration_cap || *iteration_cap >= 0, "SCF iteration allowances must be nonnegative");
    const int iteration_limit = control ? static_cast<int>(control->settings.max_updates)
        : iteration_cap.value_or(param.maxiter());
    MADNESS_CHECK_THROW(iteration_limit >= 0, "SCF maxiter must be nonnegative");
    std::optional<OrbitalComparison> previous;
    iteration::IterationMetrics metrics;
    std::optional<iteration::Decision> decision;
    iteration::Progress shared_progress;

    // Iteration is the number of completed main updates. The final produced
    // state is evaluated even when the allowance is zero or exhausted.
    for (int iter = 0; iter <= iteration_limit; ++iter) {
        iteration::ElapsedTimer<> iteration_timer;
        iteration::IterationTiming timing;
        if (world.rank() == 0 && param.print_level() > 1)
            printf("\nIteration %d at time %.1fs\n\n", iter, wall_time());
        // Tiling the transform bounds the transient memory of the rotated orbitals, which only
        // threatens at high precision. Below that it only buys an extra truncation per tile.
        // Take the untiled path except at the tight protocols.
        const bool tile_localize = FunctionDefaults<3>::get_thresh() < 1.e-7;

        // Rotate one spin's orbitals by its localization matrix. When tiled it rotates min_tile
        // orbitals at a time, bounding the transient to that many functions rather than all of them.
        auto rotate_orbitals = [&world, tile_localize](vecfuncT& v, const tensorT& UT) {
            if (tile_localize) {
                const size_t min_tile = 10;
                const size_t ntile = std::min(v.size(), min_tile);
                vecfuncT rotated(v.size());
                for (size_t ilo = 0; ilo < v.size(); ilo += ntile) {
                    const size_t iend = std::min(ilo + ntile, v.size());
                    auto U_slice = copy(transpose(UT)(_, Slice(ilo, iend - 1)));
                    auto tmp = transform(world, v, U_slice);
                    truncate(world, tmp);
                    for (size_t i = ilo; i < iend; ++i) rotated[i] = tmp[i - ilo];
                }
                v = rotated;
            } else {
                v = transform(world, v, transpose(UT));
                truncate(world, v);
            }
            normalize(world, v);
        };

        // Applying a near-identity localization rotation churns the trees and de-syncs
        // the KAIN history (the stored subspace is never rotated), so skip the transform
        // when the localizer barely moved anything: accumulated drift re-engages it by
        // growing past the threshold on a later iteration.
        auto max_offdiag = [](const tensorT& U) {
            double m = 0.0;
            for (long i = 0; i < U.dim(0); ++i)
                for (long j = 0; j < U.dim(1); ++j)
                    if (i != j) m = std::max(m, std::abs(U(i, j)));
            return m;
        };
        const double localize_skip_tol = 0.01;

        if (param.do_localize()) {
            START_TIMER(world);
            Localizer localizer(world, aobasis, molecule, ao);
            localizer.set_method(param.localize_method());
            double t_matrix = 0.0, t_transform = 0.0;
            {
                // Localize the occupied orbitals only. Virtuals (nvalpha > 0) must not
                // enter: a set spanning the occupation boundary licenses
                // determinant-changing rotations, and even fenced virtuals are wanted
                // canonical for eigenvalue analysis, not gauge-churned every iteration.
                const size_t nocc = param.nalpha();
                vecfuncT amo_occ(amo.begin(), amo.begin() + nocc);
                MolecularOrbitals<double, 3> mo(amo_occ, copy(aeps(Slice(0, long(nocc) - 1))), {},
                                                copy(aocc(Slice(0, long(nocc) - 1))),
                                                std::vector<int>(aset.begin(), aset.begin() + nocc));
                localizer.set_pivot_state(&localize_pivot_state_a);
                const double t_loc0 = wall_time();
                tensorT UT = localizer.compute_localization_matrix(world, mo, iter == 0);
                const double t_loc1 = wall_time();
                const double offdiag = max_offdiag(UT);
                if (offdiag > localize_skip_tol) {
                    UT.screen(trantol);
                    rotate_orbitals(amo_occ, UT);
                    for (size_t i = 0; i < nocc; ++i) amo[i] = amo_occ[i];
                } else if (world.rank() == 0 && param.print_level() >= 3) {
                    printf("  localize: rotation skipped (max offdiag %.1e)\n", offdiag);
                }
                t_matrix += t_loc1 - t_loc0;
                t_transform += wall_time() - t_loc1;
            }
            if (!param.spin_restricted() && param.nbeta() != 0) {
                const size_t noccb = param.nbeta();
                vecfuncT bmo_occ(bmo.begin(), bmo.begin() + noccb);
                MolecularOrbitals<double, 3> mo(bmo_occ, copy(beps(Slice(0, long(noccb) - 1))), {},
                                                copy(bocc(Slice(0, long(noccb) - 1))),
                                                std::vector<int>(bset.begin(), bset.begin() + noccb));
                localizer.set_pivot_state(&localize_pivot_state_b);
                const double t_loc0 = wall_time();
                tensorT UT = localizer.compute_localization_matrix(world, mo, iter == 0);
                const double t_loc1 = wall_time();
                if (max_offdiag(UT) > localize_skip_tol) {
                    UT.screen(trantol);
                    rotate_orbitals(bmo_occ, UT);
                    for (size_t i = 0; i < noccb; ++i) bmo[i] = bmo_occ[i];
                }
                t_matrix += t_loc1 - t_loc0;
                t_transform += wall_time() - t_loc1;
            }
            // split the localize timer: matrix = the localizer optimization (incl. U
            // replication); transform = screen + the nmo^2 orbital rotation
            if (world.rank() == 0 && param.print_level() >= 3)
                printf("  localize phases: matrix %.2fs transform %.2fs\n", t_matrix, t_transform);
            END_TIMER(world, "localize");
        }

        if (iter < 2 || iter % 10 == 0) {
            auto arho = make_density(world, aocc, amo);
            auto brho = param.nbeta() ? (param.spin_restricted() ? arho : make_density(world, bocc, bmo)) : functionT(world);
            START_TIMER(world);
            loadbal(world, arho, brho, arho_old, brho_old, subspace);
            END_TIMER(world, "Load balancing");
        }
        if (world.rank() == 0 && param.print_level() > 2) print("Initial orbital evaluation");
        auto evaluation = evaluate_orbitals(world, collect_kinetic);
        bool rotated = false;
        if (!param.do_localize()) {
            diag_fock_matrix(world, evaluation.fock_alpha, amo, evaluation.potential_alpha,
                             aeps, aocc, FunctionDefaults<3>::get_thresh());
            if (param.have_beta())
                diag_fock_matrix(world, evaluation.fock_beta, bmo, evaluation.potential_beta,
                                 beps, bocc, FunctionDefaults<3>::get_thresh());
            rotated = true;
        } else {
            rotated = canonicalize_virtuals(world, evaluation.fock_alpha, amo,
                                             evaluation.potential_alpha, param.nalpha());
            if (param.have_beta())
                rotated = canonicalize_virtuals(world, evaluation.fock_beta, bmo,
                                                 evaluation.potential_beta, param.nbeta()) || rotated;
        }
        // Truncation/normalization during preparation can change the physical
        // state. Rebuild its measurements before applying BSH, not afterward.
        if (rotated) {
            if (world.rank() == 0 && param.print_level() > 2) print("Prepared orbital reevaluation");
            evaluation = OrbitalEvaluation{};
            evaluation = evaluate_orbitals(world, collect_kinetic);
        }
        auto residual = evaluate_residual(world, evaluation);

        auto assess = [&](const OrbitalEvaluation& state, const OrbitalResidual& raw) {
            if (control) {
                metrics = measure_iteration(world, state, raw,
                    {control->task.task_id, control->settings.protocol,
                     std::size_t(iter), control->task.context_id}, previous);
                bool valid = true;
                for (const auto& [metric, value] : metrics.states[0].metrics)
                    valid = valid && value.status != iteration::Availability::invalid;
                shared_progress = {std::size_t(iter), control->previous_updates + std::size_t(iter), valid};
                decision = iteration::decide(control->settings, control->task, shared_progress, metrics, control->final_protocol);
                MADNESS_CHECK_THROW(valid, "invalid shared SCF measurement");
                IterationCheckpoint step{};
                step.iteration = iter;
                step.threshold = FunctionDefaults<3>::get_thresh();
                step.bsh_residual = raw.maximum;
                return step;
            }
            const bool comparable = iter > 0;
            const double da = comparable ? (state.alpha_density - arho_old).norm2() : 0.0;
            const double db = comparable ? (state.beta_density - brho_old).norm2() : 0.0;
            const auto density = comparable && checkpoint_observer
                ? density_change_norms(world, state.alpha_density, state.beta_density, arho_old, brho_old)
                : DensityChanges{};
            const double de = comparable ? std::abs(state.energy - previous_energy) : 0.0;
            const double dt = comparable ? std::abs(state.kinetic - previous_kinetic) : 0.0;
            MADNESS_CHECK_THROW(std::isfinite(state.energy) && std::isfinite(state.kinetic) &&
                               std::isfinite(da) && std::isfinite(db) && std::isfinite(raw.maximum),
                               "invalid SCF measurement");
            auto measurement = [](double value, bool available, const char* units) {
                return json{{"value", available ? json(value) : json(nullptr)},
                            {"availability", available ? "measured" : "unavailable"}, {"units", units}};
            };
            json measured = {{"bsh_residual", measurement(raw.maximum, true, "dimensionless")},
                             {"charge_density_change", measurement(density.charge, comparable, "a0^(-3/2)")},
                             {"energy_change", measurement(de, comparable, "hartree")}};
            if (explicit_targets.contains("absolute_kinetic_trace_change")) {
                auto trace = function_metric_trace_change(function_residual_record(state.kinetic_diagonal).at("blocks"),
                                                         function_residual_record(previous_kinetic_diagonal).at("blocks"));
                trace["units"] = "hartree";
                trace["quantity"] = "absolute_kinetic_trace_change";
                measured["absolute_kinetic_trace_change"] = trace;
            }
            const auto accuracy = evaluate_explicit_criteria(measured, explicit_targets);
            MADNESS_CHECK_THROW(accuracy.at("status") != "invalid", "invalid explicitly requested SCF accuracy measurement");
            // Endpoint reevaluation replaces the pending sample: it does not
            // append an extra progress/history entry or create a new baseline.
            auto history = progress_history;
            history.push_back(accuracy.at("criteria"));
            auto progress = progress_window > 0
                ? explicit_progress(history, progress_window, progress_improvement, has_next_supplied_protocol_level, false)
                : json{{"status", "disabled"}, {"action", "continue"}};
            MADNESS_CHECK_THROW(progress.at("action") != "stop_invalid", "invalid configured SCF progress evidence");
            const bool stalled = progress.at("status") == "stalled";
            progress["has_next_protocol_level"] = has_next_supplied_protocol_level;
            progress["action_applied"] = stalled;
            if (checkpoint_observer && has_next_supplied_protocol_level) {
                progress["fixed_intermediate_work"] = true;
                progress["action_applied"] = false;
            }
            const auto limits = engine_check_limits(param.dconv(), FunctionDefaults<3>::get_thresh(),
                                                     molecule.natom(), param.get<bool>("conv_only_dens"));
            const bool engine_passed = comparable && da < limits.density && db < limits.density &&
                                       (!limits.bsh_checked || raw.maximum < limits.bsh);
            const bool criteria_met = !explicit_targets.empty() && accuracy.at("status") == "satisfied";
            const auto stop = convergence::protocol_level_exit({decider, engine_passed, criteria_met, stalled, iter,
                iteration_limit, /*forced_iterations=*/0, !checkpoint_observer || !has_next_supplied_protocol_level});
            return IterationCheckpoint{iter, FunctionDefaults<3>::get_thresh(), state.energy, da, db,
                raw.maximum, comparable, false, state.kinetic, de, dt, arho_old, brho_old,
                previous_energy, previous_kinetic, iter - 1, raw.components, density.charge, density.spin,
                state.kinetic_diagonal, previous_kinetic_diagonal, accuracy, progress, stop, engine_passed};
        };
        auto is_endpoint = [&](const IterationCheckpoint& step) {
            return control ? decision->action != iteration::Action::update
                           : step.protocol_level_stop != convergence::StopReason::in_progress;
        };
        auto step = scf_continuation::assess_prepared_endpoint(
            [&] { return assess(evaluation, residual); }, [&] {
            prepare_final_orbitals(world, evaluation);
            if (world.rank() == 0 && param.print_level() > 2) print("Final orbital reevaluation");
            // The old accelerator history no longer describes this orbital basis.
            subspace.clear();
            Q = tensorT();
            residual = OrbitalResidual{};
            evaluation = OrbitalEvaluation{};
            evaluation = evaluate_orbitals(world, collect_kinetic);
            residual = evaluate_residual(world, evaluation);
        }, is_endpoint);
        const bool stopped = is_endpoint(step);
        step.final_rotation = stopped;
        current_energy = evaluation.energy;
        e_data.add_data(evaluation.energies);
        last_fock_alpha = evaluation.fock_alpha;
        last_fock_beta = evaluation.fock_beta;
        if (!control) progress_history.push_back(step.explicit_accuracy.at("criteria"));
        if (world.rank() == 0 && param.print_level() > 1) {
            std::vector<std::pair<std::string, double>> energies;
            for (const auto& term : std::vector<std::pair<const char*, const char*>>{
                    {"Kinetic", "e_kinetic"}, {"Nonlocal pseudopotential", "e_local"},
                    {"Nuclear attraction", "e_nuclear"}, {"Coulomb", "e_coulomb"},
                    {"PCM", "e_pcm"}, {"Exchange-correlation", "e_xc"},
                    {"Nuclear repulsion", "e_nrep"}})
                energies.emplace_back(term.first, evaluation.energies.at(term.second));
            if (dispersion.active()) energies.emplace_back("Dispersion (D3)", evaluation.energies.at("e_disp"));
            energies.emplace_back("Total", evaluation.energy);
            if (iteration::prints(iteration::verbosity(param.print_level()), iteration::needed::energy_breakdown))
                iteration::write_value_table(std::cout, "Energy breakdown (hartree)", energies, 8);
            if (!control) print("density changes", step.density_alpha, step.density_beta, "BSH residual", step.bsh_residual);
        }
        if (stopped) {
            const bool converged = control ? decision->action == iteration::Action::complete
                                          : step.protocol_level_stop == convergence::StopReason::converged;
            last_calculation_outcome = CalculationOutcome{converged,
                control ? decision->reason : convergence::to_string(step.protocol_level_stop)};
            if (!control && converged && step.engine_check_passed) {
                converged_for_thresh = FunctionDefaults<3>::get_thresh();
                converged_for_dconv = dconv;
            }
            // Orbital energies must describe the evaluated, published vectors.
            for (long i = 0; i < aeps.size(); ++i) aeps[i] = evaluation.fock_alpha(i, i);
            if (param.have_beta())
                for (long i = 0; i < beps.size(); ++i) beps[i] = evaluation.fock_beta(i, i);
            // Localized expectation values remain in aeps/beps. The DOS
            // spectrum is a separate collective calculation on the final state.
            tensorT spectrum_alpha, spectrum_beta;
            if (param.print_level() > 1) {
                auto spectrum = [&](const tensorT& fock, const vecfuncT& mo, const char* spin) {
                    iteration::ElapsedTimer<> timer;
                    tensorT rotation, values;
                    auto overlap = matrix_inner(world, mo, mo, true);
                    const double overlap_seconds = timer.lap();
                    sygvp(world, fock, overlap, 1, rotation, values);
                    const double eigen_seconds = timer.lap();
                    if (world.rank() == 0 && iteration::prints(iteration::verbosity(param.print_level()), iteration::needed::final_orbital_timing))
                        iteration::write_value_table(std::cout, std::string("Final orbital spectrum: ") + spin +
                            " (wall seconds, driver rank)", {{"Overlap", overlap_seconds}, {"Fock eigensolve", eigen_seconds}});
                    return values;
                };
                spectrum_alpha = spectrum(evaluation.fock_alpha, amo, "alpha");
                if (param.have_beta()) spectrum_beta = spectrum(evaluation.fock_beta, bmo, "beta");
            }
            if (world.rank() == 0 && param.print_level() > 1) {
                if (converged) print("\nConverged!\n");
                print("alpha eigenvalues", spectrum_alpha);
                if (param.have_beta()) print("beta eigenvalues", spectrum_beta);
                auto write_energies = [&](const std::string& filename, const tensorT& eps) {
                    std::ofstream output(filename);
                    output << "# " << std::setw(8) << eps.size() << '\n' << std::fixed << std::setprecision(8);
                    for (long i = 0; i < eps.size(); ++i) output << std::setw(13) << eps[i] << '\n';
                };
                write_energies(param.prefix() + (param.have_beta() ? ".energies_alpha.dat" : ".energies.dat"), spectrum_alpha);
                if (param.have_beta()) write_energies(param.prefix() + ".energies_beta.dat", spectrum_beta);
            }
        }
        timing.steps.emplace_back("prepare/evaluate/decide", iteration_timer.lap());
        if (checkpoint_observer) checkpoint_observer(world, *this, step);
        if (control && control->observer) control->observer(world, *this, metrics, *decision, shared_progress);
        timing.steps.emplace_back("checkpoint/report", iteration_timer.lap());
        const auto report_timing = [&] {
            timing.seconds = iteration_timer.seconds();
            if (control && control->timing_observer) control->timing_observer(metrics.info, timing);
            if (control && world.rank() == 0 && iteration::prints(iteration::verbosity(param.print_level()), iteration::needed::iteration_timing))
                iteration::write_iteration_timing(std::cout, "SCF", metrics.info, timing);
        };
        if (stopped) { report_timing(); break; }
        // Keep the preceding evaluated state for changes, never a pre-rotation
        // endpoint or an alias of the orbitals about to be updated.
        arho_old = evaluation.alpha_density;
        brho_old = evaluation.beta_density;
        previous_energy = evaluation.energy;
        previous_kinetic = evaluation.kinetic;
        previous_kinetic_diagonal = evaluation.kinetic_diagonal;
        if (control) previous = OrbitalComparison{metrics.info, evaluation.alpha_density,
            evaluation.beta_density, evaluation.energy, evaluation.kinetic};
        update_subspace(world, residual, subspace, Q);
        timing.steps.emplace_back("advance", iteration_timer.lap());
        report_timing();
    }
    // The converged Fock matrices, merged by level into <prefix>.fock.json.
    // A solve bound to a node (control) saves them in the node archive
    // instead (SCFCheckpoint::save), and nothing reads this copy there.
    if (!control && world.rank() == 0) {
        const std::string name = param.prefix() + ".fock.json";
        json fock_json;
        if (std::ifstream fock_file(name); fock_file) fock_file >> fock_json;
        fock_json.merge_patch(fock_record(FunctionDefaults<3>::get_thresh(), FunctionDefaults<3>::get_k()));
        std::ofstream fock_out(name);
        fock_out << std::setw(4) << fock_json << std::endl;
    }

    // compute the dipole moment
    functionT rho = make_density(world, aocc, amo);
    if (!param.spin_restricted()) {
        if (param.nbeta())
            rho += make_density(world, bocc, bmo);
    } else {
        rho.scale(2.0);
    }
    dipole(world, rho);

    if (world.rank() == 0 and (param.print_level() > 1)) {
        if (param.do_localize())
            print(
                    "Orbitals are localized - energies are diagonal Fock matrix elements\n");
        else
            print("Orbitals are eigenvectors - energies are eigenvalues\n");
        if (param.nwfile() == "none") print("Analysis of alpha MO vectors");
    }

    if (param.nwfile() == "none") {
        analyze_vectors(world, amo, ao, vtol, molecule, param.print_level(), aobasis, aocc, aeps);
        if (param.nbeta() != 0 && !param.spin_restricted()) {
            if (world.rank() == 0 and (param.print_level() > 1))
                print("Analysis of beta MO vectors");

            analyze_vectors(world, bmo, ao, vtol, molecule, param.print_level(), aobasis, bocc, beps);
        }
    }

    return decision;
}        // end solve function

} // namespace madness
