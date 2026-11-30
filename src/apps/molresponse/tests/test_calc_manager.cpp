// ===========================================================================
// CalcManager scheduling-core tests (doc 15, 15a). Pure C++, no MPI / no MRA
// runtime — exercises build_dag, planned_action, prerequisites_converged, and
// schedule against hand-written snapshots of the saved states, and
// node_snapshot, which builds that snapshot from node descriptions.
// ===========================================================================

#include "../calc/calc_manager.hpp"
#include "../calc/node_snapshot.hpp"
#include "../ResponsePropertyPlanner.hpp"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <cstdio>
#include <stdexcept>
#include <string>

using namespace molresponse_v3;
using nlohmann::json;

namespace {

int failed = 0;

#define EXPECT(cond, label)                                                \
  do {                                                                     \
    if (cond) { std::printf("  [PASS]  %s\n", label); }                    \
    else      { std::printf("  [FAIL]  %s\n", label); ++failed; }          \
  } while (0)

const CalcNode *find_id(const std::vector<CalcNode> &dag, const std::string &id) {
  for (const auto &n : dag)
    if (n.id == id) return &n;
  return nullptr;
}

bool wave_has(const std::vector<WorkItem> &w, const std::string &id) {
  for (const auto &it : w)
    if (it.node->id == id) return true;
  return false;
}

[[maybe_unused]] NodeAction action_in(const std::vector<WorkItem> &w, const std::string &id) {
  for (const auto &it : w)
    if (it.node->id == id) return it.action;
  return NodeAction::Skip; // sentinel "not present"
}

// An empty snapshot (nothing saved), in node_snapshot's shape.
json empty_meta() {
  return json{{"protocols", json::object()},
              {"fd_states", json::object()},
              {"excited_states", json::object()},
              {"vbc_states", json::object()}};
}

// Register a protocol key in the registry.
void put_protocol(json &m, double thresh) {
  const int k = default_k_for_thresh(thresh);
  m["protocols"][protocol_key(thresh, k)] = {{"thresh", thresh}, {"k", k}};
}

// Write an fd_states entry. `iter` = the last attempt's iteration count
// (save-side state.iter).
void put_fd(json &m, const std::string &pert, double thresh, double freq,
            bool converged, bool diverged = false, int iter = 0,
            bool stalled = false) {
  const std::string key = protocol_key_at(thresh);
  const std::string fk  = freq_key(freq);
  put_protocol(m, thresh);
  m["fd_states"][pert][key][fk] = {{"freq", freq},
                                   {"converged", converged},
                                   {"diverged", diverged},
                                   {"iter", iter},
                                   {"stalled", stalled}};
}

void put_es(json &m, double thresh, bool converged, bool diverged = false) {
  const std::string key = protocol_key_at(thresh);
  put_protocol(m, thresh);
  m["excited_states"][key] = {{"converged", converged},
                              {"diverged", diverged}};
}

// ES bundle entry with the identity + progress fields node_snapshot records
// (type "tda"/"full", shell, n_roots, iter). put_es above writes an entry
// with no identity fields.
void put_es_bundle(json &m, double thresh, bool converged, const std::string &type,
                   int n_roots, bool stalled = false, int iter = 0,
                   bool diverged = false) {
  const std::string key = protocol_key_at(thresh);
  put_protocol(m, thresh);
  m["excited_states"][key] = {{"type", type},         {"shell", "closed"},
                              {"n_roots", n_roots},
                              {"converged", converged}, {"diverged", diverged},
                              {"stalled", stalled},   {"iter", iter}};
}

void put_vbc(json &m, const std::string &id, double thresh, bool converged,
             bool diverged = false) {
  const std::string key = protocol_key_at(thresh);
  put_protocol(m, thresh);
  m["vbc_states"][id][key] = {{"converged", converged}, {"diverged", diverged}};
}

// The session gives every schedulable state a plan; a fresh one starting at
// `start` for each node of `dag`.
StatePlans fresh_plans(const std::vector<CalcNode> &dag, double start) {
  StatePlans plans;
  for (const auto &n : dag)
    if (!n.is_symbolic()) plans[n.id] = StatePlan{StatePlan::Kind::fresh, start, ""};
  return plans;
}

} // namespace

int main() {
  const std::vector<double> P = {1e-4, 1e-6};

  // ====== build_dag: polarizability on x,y,z ===============================
  std::printf("=== build_dag: alpha(0.057) x/y/z ===\n");
  {
    ResponsePropertyRequest r;
    r.kind = ResponsePropertyKind::Polarizability;
    r.frequencies = {0.057};
    r.protocol_thresholds = P;
    auto dag = build_dag(plan_one(r), /*n_atoms=*/3);
    EXPECT(dag.size() == 3, "3 FD nodes");
    EXPECT(find_id(dag, "fd:dipole_x@f0.05700") != nullptr, "dipole_x node id");
    const CalcNode *zx = find_id(dag, "fd:dipole_z@f0.05700");
    EXPECT(zx && zx->kind == CalcKind::FD && std::abs(zx->freq - 0.057) < 1e-9,
           "dipole_z node fields");
  }

  // ====== build_dag: nuclear_all expands to 3N ============================
  std::printf("=== build_dag: nuclear_all expansion ===\n");
  {
    ResponsePropertyRequest r;
    r.kind = ResponsePropertyKind::PolarizabilityGradient;
    r.gradient_mode = GradientMode::Nuclear;
    r.frequencies = {0.0};
    r.protocol_thresholds = P;
    auto plan = plan_one(r);
    auto dag = build_dag(plan, /*n_atoms=*/2);  // 2 atoms × 3 axes = 6 nuc nodes
    int nuc = 0;
    for (const auto &n : dag)
      if (n.kind == CalcKind::NuclearFD) ++nuc;
    EXPECT(nuc == 6, "2 atoms × 3 axes = 6 NuclearFD nodes");
    EXPECT(find_id(dag, "fd:nuc_0_x@f0.00000") != nullptr, "nuc atom0 x");
    EXPECT(find_id(dag, "fd:nuc_1_z@f0.00000") != nullptr, "nuc atom1 z");
    for (const auto &n : dag)
      EXPECT(!(n.kind == CalcKind::NuclearFD && n.pert.is_all_atoms()),
             "no unexpanded all-atoms sentinel remains");
    // Full Raman: the 9 sentinel VBC expand to one node per atom, each naming
    // its concrete legs as prerequisites.
    int vbc = 0; bool concrete = true, prereq_ok = true;
    for (const auto &n : dag) {
      if (n.kind != CalcKind::VBC) continue;
      ++vbc;
      concrete = concrete && !n.pert_c.is_all_atoms();
      prereq_ok = prereq_ok && n.prerequisites.size() == 2 &&
                  n.prerequisites[0] == fd_node_id(n.pert, n.freq) &&
                  n.prerequisites[1] == fd_node_id(n.pert_c, n.freq_c);
    }
    EXPECT(vbc == 18, "9 sentinel VBC x 2 atoms = 18 VBC nodes");
    EXPECT(concrete, "no VBC keeps the all-atoms sentinel");
    EXPECT(prereq_ok, "each VBC depends on its concrete dipole and nuclear legs");
    EXPECT(find_id(dag, "vbc:dipole_x__nuc_1_z@f0.00000_f0.00000") != nullptr,
           "vbc dipole_x x nuc_1_z node id");
  }

  // ====== build_dag: resonance Raman -> ES + symbolic derived FD ===========
  std::printf("=== build_dag: resonant gradient (ES + derived) ===\n");
  {
    ResponsePropertyRequest r;
    r.kind = ResponsePropertyKind::PolarizabilityGradient;
    r.gradient_mode = GradientMode::Resonant;
    r.n_roots = 4;
    r.tpa = true;   // this case pins the DERIVED-FD DAG mechanics, so ask for the legs
    r.protocol_thresholds = P;
    auto dag = build_dag(plan_one(r), 0);
    const CalcNode *es = find_id(dag, "es:tda_n4");
    EXPECT(es && es->kind == CalcKind::ES && es->n_roots == 4, "ES node");
    const CalcNode *d = find_id(dag, "dfd:dipole_x@*");
    EXPECT(d && d->is_symbolic(), "derived FD is symbolic");
    EXPECT(d && d->prerequisites.size() == 1 && d->prerequisites[0] == "es:tda_n4",
           "derived FD hard-deps the ES bundle");
  }

  // ====== prerequisites_converged: VBC-like synthetic dep ==============================
  std::printf("=== prerequisites_converged (synthetic VBC dep) ===\n");
  {
    std::vector<CalcNode> dag;
    CalcNode b; b.kind = CalcKind::FD; b.pert = Perturbation::dipole(0);
    b.freq = 0.05; b.protocols = P; b.id = fd_node_id(b.pert, b.freq);
    CalcNode c; c.kind = CalcKind::FD; c.pert = Perturbation::dipole(1);
    c.freq = 0.07; c.protocols = P; c.id = fd_node_id(c.pert, c.freq);
    CalcNode vbc; vbc.kind = CalcKind::VBC; vbc.id = "vbc:test";
    vbc.protocols = P; vbc.prerequisites = {b.id, c.id};
    dag = {b, c, vbc};

    json m = empty_meta();
    EXPECT(!prerequisites_converged(vbc, dag, m, 1e-6), "deps absent -> not ready");
    put_fd(m, "dipole_x", 1e-6, 0.05, true);
    EXPECT(!prerequisites_converged(vbc, dag, m, 1e-6), "one dep ready -> still not ready");
    put_fd(m, "dipole_y", 1e-6, 0.07, true);
    EXPECT(prerequisites_converged(vbc, dag, m, 1e-6), "both deps converged -> ready");
    // Same deps but at a coarser protocol step must NOT satisfy a finer protocol step.
    json m2 = empty_meta();
    put_fd(m2, "dipole_x", 1e-4, 0.05, true);
    put_fd(m2, "dipole_y", 1e-4, 0.07, true);
    EXPECT(!prerequisites_converged(vbc, dag, m2, 1e-6),
           "deps converged only at coarser protocol step -> not ready at finer");
  }

  // ====== schedule: two-phase, perturbation-parallel ===========================
  std::printf("=== schedule: alpha x/y/z over [1e-4,1e-6] ===\n");
  {
    ResponsePropertyRequest r;
    r.kind = ResponsePropertyKind::Polarizability;
    r.frequencies = {0.0, 0.1};            // static + dynamic per axis
    r.protocol_thresholds = P;
    auto dag = build_dag(plan_one(r), 0);  // 6 FD nodes (3 axes × 2 freqs)
    auto waves = schedule(dag, P, empty_meta(), fresh_plans(dag, 1e-4));

    // Expect: A1 (3 seed states = the ω=0 of each axis), A2 (3 dynamics @1e-4),
    //         then B (all 6 @1e-6).
    EXPECT(waves.size() == 3, "3 waves: A1, A2, B");
    if (waves.size() == 3) {
      EXPECT(waves[0].size() == 3, "A1 = 3 perturbation seed states");
      EXPECT(wave_has(waves[0], "fd:dipole_x@f0.00000") &&
             wave_has(waves[0], "fd:dipole_y@f0.00000") &&
             wave_has(waves[0], "fd:dipole_z@f0.00000"),
             "A1 holds the static (seed state) of each perturbation");
      EXPECT(waves[1].size() == 3, "A2 = 3 dynamics @ P0");
      EXPECT(wave_has(waves[1], "fd:dipole_x@f0.10000"),
             "A2 holds the dynamic frequencies");
      EXPECT(waves[2].size() == 6, "B = all 6 nodes @ 1e-6");
      for (const auto &it : waves[0])
        EXPECT(std::abs(it.thresh - 1e-4) < 1e-12 &&
               it.action == NodeAction::Fresh,
               "A1 items: thresh=1e-4, Fresh");
    }
  }

  // ====== schedule: skips converged, symbolic excluded ====================
  std::printf("=== schedule: skip converged + exclude symbolic ===\n");
  {
    // Resonant + tpa: ES bundle + symbolic derived. The case tests that the
    // scheduler EXCLUDES symbolic nodes, so the plan must contain one —
    // without tpa the roots-only plan has none and the loop passes trivially.
    ResponsePropertyRequest r;
    r.kind = ResponsePropertyKind::PolarizabilityGradient;
    r.gradient_mode = GradientMode::Resonant;
    r.n_roots = 2;
    r.tpa = true;
    r.protocol_thresholds = P;
    auto dag = build_dag(plan_one(r), 0);
    auto waves = schedule(dag, P, empty_meta(), fresh_plans(dag, 1e-4));
    for (const auto &w : waves)
      EXPECT(!wave_has(w, "dfd:dipole_x@*"),
             "symbolic derived FD never scheduled");
    // Only the ES node is schedulable -> at least one wave with es:tda_n2.
    bool es_seen = false;
    for (const auto &w : waves) es_seen |= wave_has(w, "es:tda_n2");
    EXPECT(es_seen, "ES node is scheduled");

    // Now the session loads the ES bundle as it is -> everything Skips.
    json m = empty_meta();
    put_es(m, 1e-4, true);
    put_es(m, 1e-6, true);
    StatePlans loaded;
    loaded[es_node_id(true, 2)] = StatePlan{StatePlan::Kind::load, 1e-6, protocol_key_at(1e-6), true};
    auto waves2 = schedule(dag, P, m, loaded);
    EXPECT(waves2.empty(), "fully-loaded plan schedules no work");

    // A schedulable state without a plan is refused.
    bool refused = false;
    try { (void)schedule(dag, P, m, StatePlans{}); }
    catch (const std::logic_error &) { refused = true; }
    EXPECT(refused, "a state without a plan is refused");
  }

  // ====== build_dag: Hyperpolarizability SHG -> FD + VBC nodes =============
  std::printf("=== build_dag: beta SHG (VBC nodes + prerequisites) ===\n");
  {
    ResponsePropertyRequest r;
    r.kind = ResponsePropertyKind::Hyperpolarizability;
    r.beta_process = BetaProcess::SHG;
    r.frequencies = {0.05};
    r.axes = {'x', 'y'};
    r.protocol_thresholds = P;
    auto dag = build_dag(plan_one(r), 0);
    // FD at omega and 2*omega (beta_freqs SHG) for x and y -> 4 FD nodes.
    EXPECT(find_id(dag, "fd:dipole_x@f0.05000") != nullptr, "FD x @ omega");
    EXPECT(find_id(dag, "fd:dipole_x@f0.10000") != nullptr, "FD x @ 2omega");
    // VBC: one per (B,C) axis pair at (omega,omega) -> 4 nodes (xx,xy,yx,yy).
    int nvbc = 0;
    for (const auto &n : dag) if (n.kind == CalcKind::VBC) ++nvbc;
    EXPECT(nvbc == 4, "4 VBC nodes (x,y x x,y)");
    const CalcNode *vbc_xy =
        find_id(dag, "vbc:dipole_x__dipole_y@f0.05000_f0.05000");
    EXPECT(vbc_xy != nullptr, "VBC(x,y) node id");
    EXPECT(vbc_xy && vbc_xy->prerequisites.size() == 2 &&
           vbc_xy->prerequisites[0] == "fd:dipole_x@f0.05000" &&
           vbc_xy->prerequisites[1] == "fd:dipole_y@f0.05000",
           "VBC(x,y) prerequisites = FD(x,omega), FD(y,omega)");
  }

  // ====== prerequisites_converged gate for a VBC node =====================
  std::printf("=== VBC prerequisites_converged gate ===\n");
  {
    ResponsePropertyRequest r;
    r.kind = ResponsePropertyKind::Hyperpolarizability;
    r.beta_process = BetaProcess::SHG;
    r.frequencies = {0.05};
    r.axes = {'x'};
    r.protocol_thresholds = {1e-4};
    auto dag = build_dag(plan_one(r), 0);
    const CalcNode *vbc =
        find_id(dag, "vbc:dipole_x__dipole_x@f0.05000_f0.05000");
    EXPECT(vbc != nullptr, "VBC(x,x) present");
    json m = empty_meta();
    EXPECT(vbc && !prerequisites_converged(*vbc, dag, m, 1e-4),
           "FD prereq absent -> VBC not ready");
    put_fd(m, "dipole_x", 1e-4, 0.05, /*converged=*/true);
    EXPECT(vbc && prerequisites_converged(*vbc, dag, m, 1e-4),
           "FD(x,0.05) converged -> VBC ready");
  }

  // ====== schedule gating of a VBC node ===================================
  std::printf("=== VBC schedule gating ===\n");
  {
    ResponsePropertyRequest r;
    r.kind = ResponsePropertyKind::Hyperpolarizability;
    r.beta_process = BetaProcess::SHG;
    r.frequencies = {0.05};
    r.axes = {'x'};
    r.protocol_thresholds = {1e-4};
    auto dag = build_dag(plan_one(r), 0);
    const CalcNode *vbc =
        find_id(dag, "vbc:dipole_x__dipole_x@f0.05000_f0.05000");

    // schedule: VBC excluded until its FD prereqs converge.
    json m0 = empty_meta();
    auto w0 = schedule(dag, {1e-4}, m0, fresh_plans(dag, 1e-4));
    bool vbc_scheduled = false;
    for (const auto &wave : w0)
      if (wave_has(wave, vbc->id)) vbc_scheduled = true;
    EXPECT(!vbc_scheduled, "VBC not scheduled while FD prereq unconverged");
  }

  // ====== ES prerequisite: the bundle on disk must BE the requested bundle ===
  // review/findings C5: a converged TDA bundle must not satisfy a later RPA (or
  // larger n_roots) request in the same calc dir.
  std::printf("=== ES prerequisite: bundle identity (type, n_roots) ===\n");
  {
    ResponsePlan plan;
    plan.es.push_back({/*tda=*/false, /*n_roots=*/2, {1e-4}});
    json m = empty_meta();
    put_es_bundle(m, 1e-4, /*converged=*/true, "tda", 2);
    json m3 = empty_meta();
    put_es_bundle(m3, 1e-4, /*converged=*/true, "full", 2);

    // The derived-FD prerequisite must see the same identity: a converged TDA
    // bundle does not unblock legs planned for the RPA bundle.
    plan.derived_fd.push_back({Perturbation::dipole(2), "*", {1e-4}});
    auto dag2 = build_dag(plan, 0);
    const CalcNode *dfd = find_id(dag2, derived_fd_node_id(Perturbation::dipole(2), "*"));
    EXPECT(dfd && !prerequisites_converged(*dfd, dag2, m, 1e-4),
           "TDA bundle does not satisfy the RPA bundle prerequisite");
    EXPECT(dfd && prerequisites_converged(*dfd, dag2, m3, 1e-4),
           "matching bundle satisfies the prerequisite");
  }

  // ====== ES restart source: never a diverged bundle ==========================
  // review/findings C4: the ES loader preferred the exact-key bundle even
  // when it had diverged, so a Restart re-seeded from the blown-up state. The
  // selection is now a pure helper shared with the loader (mirrors the FD one).
  // ---- freq_key formatting (moved from the retired metadata test) ---------
  std::printf("=== freq_key ===\n");
  EXPECT(freq_key(0.057)  == "f0.05700", "freq_key(0.057)  == f0.05700");
  EXPECT(freq_key(0.0)    == "f0.00000", "freq_key(0.0)    == f0.00000");
  EXPECT(freq_key(0.4811) == "f0.48110", "freq_key(0.4811) == f0.48110");

  // ---- best_usable_fd_source_key: an aliased entry is not a source --------
  std::printf("=== best_usable_fd_source_key, aliased key ===\n");
  {
    const std::string f0 = freq_key(0.0);
    json meta = {
        {"protocols", {{"1e-04_k6", {{"thresh", 1e-4}, {"k", 6}}},
                       {"1e-06_k8", {{"thresh", 1.01e-6}, {"k", 8}}}}},
        {"fd_states", {{"dipole_z", {{"1e-04_k6", {{f0, {{"converged", true}}}}},
                                     {"1e-06_k8", {{f0, {{"converged", true}}}}}}}}}};
    // The saved 1.01e-6 entry is coarser than a 1e-6 target, so before this
    // rule it was the exact source and the state resumed from it.
    EXPECT(best_usable_fd_source_key(meta, "dipole_z", f0, 1e-6, 8, "1e-06_k8") == "1e-04_k6",
           "an entry saved under another threshold of the same key is skipped");
    EXPECT(best_usable_fd_source_key(meta, "dipole_z", f0, 1.01e-6, 8, "1e-06_k8") == "1e-06_k8",
           "the same threshold is still the exact source");
  }

  // ---- best_usable_es_source_key: an aliased bundle is not a source -------
  std::printf("=== best_usable_es_source_key, aliased key ===\n");
  {
    const json bundle = {{"type", "tda"}, {"shell", "closed_shell"},
                         {"n_roots", 1}, {"converged", true}};
    json meta = {
        {"protocols", {{"1e-04_k6", {{"thresh", 1e-4}, {"k", 6}}},
                       {"1e-06_k8", {{"thresh", 1.01e-6}, {"k", 8}}}}},
        {"excited_states", {{"1e-04_k6", bundle}, {"1e-06_k8", bundle}}}};
    EXPECT(best_usable_es_source_key(meta, "tda", "closed_shell", 1, 1e-6, 8, "1e-06_k8") == "1e-04_k6",
           "a bundle saved under another threshold of the same key is skipped");
    EXPECT(best_usable_es_source_key(meta, "tda", "closed_shell", 1, 1.01e-6, 8, "1e-06_k8") == "1e-06_k8",
           "the same threshold is still the exact source");
  }

  std::printf("=== best_usable_es_source_key ===\n");
  {
    const std::string k4 = protocol_key_at(1e-4), k6 = protocol_key_at(1e-6);
    json m = empty_meta();
    put_es_bundle(m, 1e-4, /*converged=*/true, "full", 2);
    put_es_bundle(m, 1e-6, /*converged=*/false, "full", 2, false, 3, /*diverged=*/true);
    EXPECT(best_usable_es_source_key(m, "full", "closed", 2, 1e-6, 8, k6) == k4,
           "diverged exact bundle is skipped; the coarser converged one is used");
    json mp = empty_meta();
    put_es_bundle(mp, 1e-4, /*converged=*/true, "full", 2);
    put_es_bundle(mp, 1e-6, /*converged=*/false, "full", 2, false, 3);
    EXPECT(best_usable_es_source_key(mp, "full", "closed", 2, 1e-6, 8, k6) == k6,
           "non-diverged exact partial is preferred");
    EXPECT(best_usable_es_source_key(m, "tda", "closed", 2, 1e-6, 8, k6).empty(),
           "type mismatch -> no source");
    EXPECT(best_usable_es_source_key(m, "full", "closed", 3, 1e-6, 8, k6).empty(),
           "n_roots mismatch -> no source");
    EXPECT(best_usable_es_source_key(empty_meta(), "full", "closed", 2, 1e-6, 8, k6).empty(),
           "empty metadata -> no source");
  }

  // ====== audit_dropped_work: planned work the run never delivered ==========
  // The VBC audit moved out of CalcManager::run so it can be tested; it now
  // also reports two-photon legs whose ES bundle never converged at its top
  // protocol level (with C12's honest climb such a bundle ends the run unconverged, and
  // the "*" legs are then never expanded — previously without any trace).
  std::printf("=== audit_dropped_work ===\n");
  {
    ResponsePropertyRequest r;
    r.kind = ResponsePropertyKind::Hyperpolarizability;
    r.beta_process = BetaProcess::SHG;
    r.frequencies = {0.0};
    r.axes = {'z'};
    r.protocol_thresholds = {1e-4};
    ResponsePlan plan = plan_one(r);
    plan.es.push_back({/*tda=*/false, /*n_roots=*/1, {1e-4}});
    plan.derived_fd.push_back({Perturbation::dipole(2), "*", {1e-4}});
    auto dag = build_dag(plan, 0);
    const std::string vbc_id = "vbc:dipole_z__dipole_z@f0.00000_f0.00000";
    const std::string dfd_id = derived_fd_node_id(Perturbation::dipole(2), "*");

    json m = empty_meta();   // nothing delivered
    auto d = audit_dropped_work(dag, m, {});
    EXPECT(d.size() == 2, "undelivered VBC and 2PA legs both reported");
    EXPECT(d.size() == 2 && d[0].value("id", "") == vbc_id &&
               d[0].value("reason", "") ==
                   "prerequisites never converged (gated out of every wave)",
           "VBC entry first, reason unchanged");
    EXPECT(d.size() == 2 && d[1].value("id", "") == dfd_id &&
               d[1].value("reason", "").find("never converged") != std::string::npos,
           "2PA legs reported with the ES bundle as the reason");

    // A node the executor declined (out_of_scope) is reported with its
    // reason, not as gated: it was scheduled and refused.
    auto s = audit_dropped_work(dag, m, {{vbc_id, "not for this ground state"}});
    EXPECT(!s.empty() && s[0].value("reason", "") == "out of scope: not for this ground state",
           "a refused VBC node carries its own reason");
    EXPECT(s.size() == 2 && s[1].value("id", "") == dfd_id,
           "a refusal does not hide the other dropped work");

    json ok = empty_meta();
    put_vbc(ok, vbc_id, 1e-4, /*converged=*/true);
    put_es_bundle(ok, 1e-4, /*converged=*/true, "full", 1);
    EXPECT(audit_dropped_work(dag, ok, {}).empty(),
           "delivered VBC + converged ES bundle -> nothing dropped");
  }

  // ====== fd_leg_accuracy: the honest per-leg verdict every property row uses ==
  // review/findings C9 + D4: alpha and beta each wrote this logic; 2PA rows had
  // none. `converged` is the STRICT verdict: an accepted-at-maxiter leg (converged
  // forced true in fd_states to unblock gates) reports converged=false.
  std::printf("=== fd_leg_accuracy ===\n");
  {
    const std::string k4 = protocol_key_at(1e-4);
    json m = empty_meta();
    put_fd(m, "dipole_z", 1e-4, 0.1, /*converged=*/true);
    m["fd_states"]["dipole_z"][k4]["f0.10000"]["bsh_residual"] = 2.5e-4;
    auto a = fd_leg_accuracy(m, Perturbation::dipole(2), 0.1, 1e-4, 6, k4);
    EXPECT(a.value("source_protocol_key", "") == k4 && a.value("converged", false) &&
               !a.value("accepted", true) && a.value("bsh_residual", 0.0) == 2.5e-4,
           "converged leg: strict verdict, source key and residual");
    m["fd_states"]["dipole_z"][k4]["f0.10000"]["accepted"] = true;
    auto b = fd_leg_accuracy(m, Perturbation::dipole(2), 0.1, 1e-4, 6, k4);
    EXPECT(!b.value("converged", true) && b.value("accepted", false),
           "accepted-at-maxiter leg reports converged=false, accepted=true");
    auto c = fd_leg_accuracy(empty_meta(), Perturbation::dipole(2), 0.1, 1e-4, 6, k4);
    EXPECT(c.value("source_protocol_key", "x").empty() && !c.value("converged", true),
           "no usable leg: empty source key, not converged");
    EXPECT(c.value("input", "") == "dipole_z" && c.value("freq", -1.0) == 0.1,
           "the leg is identified by input and freq");
  }

  // ====== StatePlan (named --continue, D-016): the planner's decision ======
  // planned_action forces each planned protocol level once; after that, Skip.
  std::printf("=== planned_action / schedule with plans ===\n");
  {
    ResponsePropertyRequest r;
    r.kind = ResponsePropertyKind::Polarizability;
    r.frequencies = {0.1};
    r.axes = {'z'};
    r.protocol_thresholds = P;
    auto dag = build_dag(plan_one(r), /*n_atoms=*/1);
    const CalcNode *fd = find_id(dag, "fd:dipole_z@f0.10000");
    const std::string k4 = protocol_key_at(1e-4), k6 = protocol_key_at(1e-6);
    // Both protocol levels saved: protocol level 1 converged, protocol level 2 at its iteration limit.
    json m = empty_meta();
    put_fd(m, "dipole_z", 1e-4, 0.1, /*converged=*/true, false, 5);
    put_fd(m, "dipole_z", 1e-6, 0.1, /*converged=*/false, false, 8);

    StatePlan load{StatePlan::Kind::load, 1e-6, k6, /*met=*/true};
    EXPECT(fd && planned_action(*fd, m, 1e-4, load, {}) == NodeAction::Skip &&
               planned_action(*fd, m, 1e-6, load, {}) == NodeAction::Skip,
           "load: Skip at every protocol level");

    StatePlan resume{StatePlan::Kind::resume, 1e-6, ""};
    EXPECT(fd && planned_action(*fd, m, 1e-4, resume, {}) == NodeAction::Skip,
           "resume: a protocol level looser than the start is never redone");
    EXPECT(fd && planned_action(*fd, m, 1e-6, resume, {}) == NodeAction::Resume,
           "resume: the start protocol level's own entry resumes");
    EXPECT(fd && planned_action(*fd, m, 1e-6, resume, {fd->id + "|" + k6}) == NodeAction::Skip,
           "resume: once this run scheduled the protocol level, Skip");

    json coarse = empty_meta();
    put_fd(coarse, "dipole_z", 1e-4, 0.1, /*converged=*/true, false, 5);
    EXPECT(fd && planned_action(*fd, coarse, 1e-6, resume, {}) == NodeAction::Restart,
           "resume with no entry at the start protocol level: Restart from the coarser one");

    StatePlan fresh{StatePlan::Kind::fresh, 1e-4, ""};
    EXPECT(fd && planned_action(*fd, m, 1e-4, fresh, {}) == NodeAction::Fresh,
           "fresh: the start protocol level ignores its saved entry");
    EXPECT(fd && planned_action(*fd, m, 1e-6, fresh, {fd->id + "|" + k4}) ==
                     NodeAction::Resume,
           "fresh: a finer protocol level is solved once in this run even if an entry exists");

    // An excited-state bundle (D-025): the source the bundle loader picks,
    // the same type and root count only.
    CalcNode es;
    es.kind = CalcKind::ES; es.tda = true; es.n_roots = 2; es.protocols = P;
    es.id = es_node_id(true, 2);
    json bundles = empty_meta();
    put_es_bundle(bundles, 1e-4, /*converged=*/true, "tda", 2);
    bundles["excited_states"][k4]["shell"] = "closed_shell";
    EXPECT(planned_action(es, bundles, 1e-4, resume, {}) == NodeAction::Skip &&
               planned_action(es, bundles, 1e-6, resume, {}) == NodeAction::Restart,
           "ES resume: the finer protocol level restarts from the bundle's coarser protocol level");
    StatePlan es_resume{StatePlan::Kind::resume, 1e-4, ""};
    EXPECT(planned_action(es, bundles, 1e-4, es_resume, {}) == NodeAction::Resume,
           "ES resume: the bundle at the start protocol level resumes");
    EXPECT(planned_action(es, bundles, 1e-4, fresh, {}) == NodeAction::Fresh,
           "ES fresh: the start protocol level ignores the saved bundle");
    bundles["excited_states"][k4]["n_roots"] = 3;
    EXPECT(planned_action(es, bundles, 1e-6, resume, {}) == NodeAction::Fresh,
           "ES: a bundle with another root count is not a source");

    // schedule: the planned state takes the plan.
    const StatePlans plans{{fd ? fd->id : "", resume}};
    auto waves = schedule(dag, P, m, plans);
    EXPECT(waves.size() == 1 && waves[0].size() == 1 &&
               waves[0][0].thresh == 1e-6 && waves[0][0].action == NodeAction::Resume,
           "schedule: one wave, the planned Resume at protocol level 2");
    EXPECT(schedule(dag, P, m, plans, {fd ? fd->id + "|" + k6 : ""}).empty(),
           "schedule: after the planned protocol level ran, it is Skipped");
    EXPECT(schedule(dag, P, m, {{fd ? fd->id : "", load}}).empty(),
           "schedule: a loaded state schedules nothing");
  }

  // prerequisites_converged and fd_leg_accuracy take the planner's load (D-016).
  std::printf("=== planner loads: prerequisites and leg accuracy ===\n");
  {
    const std::string k4 = protocol_key_at(1e-4);
    std::vector<CalcNode> dag(3);
    dag[0].kind = CalcKind::FD; dag[0].pert = Perturbation::dipole(0);
    dag[0].freq = 0.1; dag[0].id = fd_node_id(dag[0].pert, 0.1);
    dag[1].kind = CalcKind::FD; dag[1].pert = Perturbation::dipole(1);
    dag[1].freq = 0.1; dag[1].id = fd_node_id(dag[1].pert, 0.1);
    dag[2].kind = CalcKind::VBC; dag[2].id = "vbc:test";
    dag[2].prerequisites = {dag[0].id, dag[1].id};
    json m = empty_meta();
    put_fd(m, "dipole_x", 1e-4, 0.1, /*converged=*/false, false, 30);
    put_fd(m, "dipole_y", 1e-4, 0.1, /*converged=*/true);
    EXPECT(!prerequisites_converged(dag[2], dag, m, 1e-4),
           "an unconverged dep gates the node without plans");
    const StatePlans plans{{dag[0].id, {StatePlan::Kind::load, 1e-4, k4, true}}};
    EXPECT(prerequisites_converged(dag[2], dag, m, 1e-4, plans),
           "a dep the planner loaded counts as converged");

    auto a = fd_leg_accuracy(m, Perturbation::dipole(0), 0.1, 1e-4, 6, k4, plans);
    EXPECT(!a.value("converged", true) && a.value("met", false) &&
               a.value("decided_by", "") == "planner",
           "loaded leg: met, decided_by planner, engine flag kept");
    auto b = fd_leg_accuracy(m, Perturbation::dipole(1), 0.1, 1e-4, 6, k4, plans);
    EXPECT(b.value("converged", false) && !b.contains("met") && !b.contains("decided_by"),
           "an unplanned leg: the record is unchanged");
    const StatePlans tighter{{dag[0].id, {StatePlan::Kind::load, 1e-6,
                                          protocol_key_at(1e-6), true}}};
    auto c = fd_leg_accuracy(m, Perturbation::dipole(0), 0.1, 1e-4, 6, k4, tighter);
    EXPECT(!c.contains("met"),
           "a loaded state read through another source key is not marked met");
    // R2: a stalled final protocol level loaded with the request unmet.
    const StatePlans unmet{{dag[0].id, {StatePlan::Kind::load, 1e-4, k4, false}}};
    EXPECT(!fd_leg_accuracy(m, Perturbation::dipole(0), 0.1, 1e-4, 6, k4, unmet)
                .contains("met") &&
               !prerequisites_converged(dag[2], dag, m, 1e-4, unmet),
           "an unmet load (R2) is neither met nor a converged prerequisite");
  }

  // ====== node_snapshot: the snapshot from node descriptions (part 5e) ======
  // The scheduler reads node folders only. node_snapshot turns each node's
  // description into the entry the functions above read; `converged` is the
  // caller's verdict, never a stored field.
  std::printf("=== node_snapshot ===\n");
  {
    namespace it = madness::iteration;
    const std::string k4 = protocol_key_at(1e-4);
    auto driven = [](const std::string &pert, double freq, it::Protocol level, std::size_t updates) {
      it::NodeDescription d;
      d.kind = "driven"; d.protocol = level; d.updates_at_protocol = updates;
      d.settings = {{"perturbation", pert}, {"frequency", freq}, {"layout", "closed_shell_full"}};
      d.metrics = json::array({{{"subject", "response"}, {"metric", "bsh_residual"},
                                {"status", "measured"}, {"value", 2.5e-4}}});
      return d;
    };
    it::NodeDescription es;
    es.kind = "excited_set"; es.protocol = {1e-4, 6}; es.updates_at_protocol = 7;
    es.settings = {{"excited_model", "full"}, {"layout", "closed_shell_full"}};
    es.details = {{"n_roots", 2},
                  {"roots", json::array({{{"slot", 0}, {"root_id", "es_root_0000"}, {"omega", 0.4}},
                                         {{"slot", 1}, {"root_id", "es_root_0001"}, {"omega", 0.5}}})}};
    it::NodeDescription vbc;
    vbc.kind = "second_order"; vbc.protocol = {1e-4, 6};
    vbc.settings = {{"kind", "VBC"}, {"binding_version", 1}, {"source", "pq"}};
    vbc.lineage = json::array({{{"role", "B"}, {"name", "dipole_x-f0.05000"}},
                               {{"role", "C"}, {"name", "dipole_y-f-0.05000"}}});
    it::NodeDescription seed;
    seed.kind = "seed"; seed.protocol = {1e-6, 8};
    const std::vector<SnapshotNode> nodes{
        {"dipole_x-f0.05000", driven("dipole_x", 0.05, {1e-4, 6}, 3), true},
        {"dipole_y-f-0.05000", driven("dipole_y", -0.05, {1e-4, 6}, 4), false},
        {"excited-full", es, true},
        {"vbc-dipole_x-dipole_y-f0.05000-f-0.05000", vbc, true},
        {"some-seed", seed, true}};
    const json snap = node_snapshot(nodes);
    const json &x = snap["fd_states"]["dipole_x"][k4]["f0.05000"];
    EXPECT(x.value("converged", false) && x.value("freq", 0.0) == 0.05 && x.value("iter", 0) == 3 &&
               x.value("bsh_residual", 0.0) == 2.5e-4 && x.value("node", "") == "states/response/dipole_x-f0.05000",
           "driven node: the caller's verdict, frequency, updates, stored residual, folder");
    EXPECT(!snap["fd_states"]["dipole_y"][k4]["f-0.05000"].value("converged", true),
           "an unconverged verdict is kept");
    const json &e = snap["excited_states"][k4];
    EXPECT(e.value("type", "") == "full" && e.value("n_roots", 0) == 2 && e["roots"].size() == 2 &&
               e["roots"][1].value("omega", 0.0) == 0.5 && e.value("shell", "") == "closed_shell",
           "excited set: model, root count and root energies from the description");
    EXPECT(snap["vbc_states"].contains("vbc:dipole_x__dipole_y@f0.05000_f-0.05000") &&
               snap["vbc_states"]["vbc:dipole_x__dipole_y@f0.05000_f-0.05000"][k4].value("converged", false),
           "VBC source: id from its two inputs' names, a negative frequency included");
    EXPECT(snap["protocols"].size() == 1 && snap["protocols"][k4].value("k", 0) == 6,
           "protocols: the levels the nodes are saved at; a seed adds none");
    EXPECT(snap.dump().find("some-seed") == std::string::npos, "a seed is not a saved state");

    // The snapshot drives the same functions: the VBC gate and the audit.
    std::vector<CalcNode> dag(3);
    dag[0].kind = CalcKind::FD; dag[0].pert = Perturbation::dipole(0); dag[0].freq = 0.05;
    dag[0].id = fd_node_id(dag[0].pert, 0.05); dag[0].protocols = {1e-4};
    dag[1].kind = CalcKind::FD; dag[1].pert = Perturbation::dipole(1); dag[1].freq = -0.05;
    dag[1].id = fd_node_id(dag[1].pert, -0.05); dag[1].protocols = {1e-4};
    dag[2].kind = CalcKind::VBC; dag[2].pert = dag[0].pert; dag[2].freq = 0.05;
    dag[2].pert_c = dag[1].pert; dag[2].freq_c = -0.05; dag[2].protocols = {1e-4};
    dag[2].id = vbc_node_id(dag[2].pert, dag[2].pert_c, 0.05, -0.05);
    dag[2].prerequisites = {dag[0].id, dag[1].id};
    EXPECT(!prerequisites_converged(dag[2], dag, snap, 1e-4),
           "a source whose input is not judged converged stays gated");
    auto both = nodes;
    both[1].converged = true;
    EXPECT(prerequisites_converged(dag[2], dag, node_snapshot(both), 1e-4),
           "both inputs judged converged -> the source is ready");
    EXPECT(audit_dropped_work(dag, snap, {}).empty(), "a converged source is delivered");
    auto stale = nodes;
    stale[3].converged = false;
    EXPECT(audit_dropped_work(dag, node_snapshot(stale), {}).size() == 1,
           "a source not judged converged is reported dropped");
    EXPECT(node_snapshot({}) == empty_meta(), "no nodes -> the empty snapshot");
  }

  std::printf("\n%s  (%d failures)\n", failed ? "FAILED" : "PASSED", failed);
  return failed ? 1 : 0;
}
