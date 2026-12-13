#include <madness/chem/Drivers.hpp>
#include <madness/misc/misc.h>
#include <madness/chem/CalculationOutcome.h>
#include <madness/world/MADworld.h>

#include <cstdlib>
#include <fstream>
#include <iostream>
#include <iterator>
#include <optional>
#include <utility>

namespace fs = std::filesystem;
using namespace madness;
namespace {
int failures = 0;
void check(bool condition, const char* message) {
    if (!condition) { ++failures; std::cerr << "FAILED: " << message << '\n'; }
}

// Only the expensive numerical application is replaced; the real driver,
// context handoff, report writer and MPI failure propagation run unchanged.
class TestApplication : public Application {
public:
    explicit TestApplication(CalculationOutcome outcome, bool fail = false, bool invalid_text = false,
                             std::optional<std::pair<std::string, std::string>> entry = std::nullopt)
        : Application(Params{}), outcome_(std::move(outcome)), fail_(fail), invalid_text_(invalid_text),
          entry_(std::move(entry)) {}
    [[nodiscard]] std::optional<std::pair<std::string, std::string>> results_entry() const override {
        return entry_;
    }
    void run(const fs::path& dir) override {
        ++runs;
        if (recorded_) {
            // As the response does at its iteration limit: write the whole
            // entry, then fail.
            madness::iteration::write_results_entry(
                World::get_default(), dir.parent_path(),
                {{"calculation_id", "response"}, {"application", "molresponse"},
                 {"run", {{"stop_reason", "unconverged"}, {"unconverged", {"dipole_z-f0.00000"}}}}});
            throw madness::iteration::ResultsRecorded("response convergence criteria unmet");
        }
        if (fail_) throw std::runtime_error("numerical failure");
    }
    bool recorded_ = false;  // run() writes its own entry, then throws ResultsRecorded
    void publish_to_context(StepContext& ctx) override {
        ++publications;
        ctx.blob["qualified"] = true;
    }
    [[nodiscard]] nlohmann::json results() const override {
        return {{"type", "test"}, {"properties", {{"available", 2.0}}},
                {"description", invalid_text_ ? std::string(1, static_cast<char>(0xff)) : "valid"}};
    }
    [[nodiscard]] std::optional<CalculationOutcome> outcome() const override { return outcome_; }
    void print_parameters(World&) const override {}
    int runs = 0, publications = 0;
private:
    CalculationOutcome outcome_;
    bool fail_;
    bool invalid_text_;
    std::optional<std::pair<std::string, std::string>> entry_;
};

nlohmann::json read(const fs::path& path) {
    std::ifstream input(path);
    return nlohmann::json::parse(input);
}

void workflow_case(World& world, const fs::path& root, bool complete, bool failure) {
    auto first = std::make_shared<TestApplication>(
        CalculationOutcome{complete, complete ? "final_criteria_met" : "iteration_limit"}, failure);
    auto second = std::make_shared<TestApplication>(CalculationOutcome{true, "computed"});
    qcapp::Workflow workflow;
    workflow.addDriver(std::make_unique<qcapp::SinglePointDriver>(first));
    workflow.addDriver(std::make_unique<qcapp::SinglePointDriver>(second));
    bool stopped = false, failed = false;
    try { workflow.run(root.string()); }
    catch (const qcapp::WorkflowStopped&) { stopped = true; }
    catch (const std::runtime_error&) { failed = true; }
    check(stopped == (!complete && !failure), "controlled stop is distinct from failure");
    check(failed == failure, "computation failure remains an error");
    check(first->publications == (complete && !failure ? 1 : 0), "unfinished reference not published");
    check(second->runs == (complete && !failure ? 1 : 0), "dependent execution gated");
    world.gop.fence();
    const auto records = read(root.string() + ".calc_info.json").at("tasks");
    check(records.size() == (complete && !failure ? 2 : 1), "only executed tasks reported");
    if (failure) check(records[0].at("type") == "task_failed", "failure record preserved");
    else {
        check(records[0].at("outcome").at("complete") == complete, "completion recorded");
        check(records[0].at("properties").at("available") == 2.0, "available results survive stop");
    }
}

// A calculation that fails in a shared run leaves its entry in results.json
// with status "failed" and the error, and no calc_info.json; one with no
// results.json entry (another application) leaves nothing in results.json and
// the failure in calc_info.json.
// An application that wrote its own entry and then throws ResultsRecorded
// keeps that entry: the run is still an error, but the record is not replaced.
void recorded_failure_case(World& world, const fs::path& root) {
    auto app = std::make_shared<TestApplication>(
        CalculationOutcome{false, "iteration_limit"}, false, false,
        std::optional<std::pair<std::string, std::string>>({"response", "molresponse"}));
    app->recorded_ = true;
    qcapp::Workflow workflow;
    workflow.addDriver(std::make_unique<qcapp::SinglePointDriver>(app));
    bool failed = false;
    try { workflow.run(root.string(), true); }
    catch (const std::runtime_error&) { failed = true; }
    check(failed, "an unconverged response is still an error");
    world.gop.fence();
    const auto results_path = root / "results.json";
    check(fs::exists(results_path), "the application's entry is in results.json");
    if (!fs::exists(results_path)) return;
    const auto results = read(results_path);
    const auto& entry = results.at("calculations").at(0);
    check(!entry.contains("error") && entry.value("status", std::string()) != "failed",
          "the entry the application wrote is not replaced by a failure record");
    check(entry.at("run").at("stop_reason") == "unconverged" &&
              entry.at("run").at("unconverged").at(0) == "dipole_z-f0.00000",
          "run.stop_reason and run.unconverged survive");
}

void failure_record_case(World& world, const fs::path& root, bool has_entry) {
    auto first = std::make_shared<TestApplication>(
        CalculationOutcome{true, "final_criteria_met"}, true, false,
        has_entry ? std::optional<std::pair<std::string, std::string>>({"response", "molresponse"})
                  : std::nullopt);
    qcapp::Workflow workflow;
    workflow.addDriver(std::make_unique<qcapp::SinglePointDriver>(first));
    bool failed = false;
    try { workflow.run(root.string(), true); }
    catch (const std::runtime_error&) { failed = true; }
    check(failed, "a failure in a shared run is still an error");
    world.gop.fence();
    const auto results_path = root / "results.json";
    const fs::path report = root.string() + ".calc_info.json";
    if (!has_entry) {
        check(!fs::exists(results_path), "no results.json entry for an application that writes none");
        check(fs::exists(report) && read(report).at("tasks").at(0).at("type") == "task_failed",
              "calc_info.json records the failure of an application without an entry");
        return;
    }
    check(!fs::exists(report), "no calc_info.json for a workflow of results.json applications");
    check(fs::exists(results_path), "a failed calculation leaves results.json");
    if (!fs::exists(results_path)) return;
    const auto results = read(results_path);
    const auto& entry = results.at("calculations").at(0);
    check(entry.at("calculation_id") == "response" && entry.at("application") == "molresponse",
          "failed entry named by the application");
    check(entry.at("status") == "failed", "failed entry has status failed");
    check(entry.at("error").at("message") == "numerical failure", "failed entry holds the error");
    check(entry.at("error").at("task_index") == 0, "failed entry holds the task index");
    std::ifstream summary(root / "summary.txt");
    const std::string text((std::istreambuf_iterator<char>(summary)), std::istreambuf_iterator<char>());
    check(text.find("NOT COMPLETE") == 0 && text.find("response: failed: numerical failure") != std::string::npos,
          "summary.txt reports the failure");
}

// The calc_info.json rule: a shared run writes it only when the workflow
// includes an application with no results.json entry, and then in full, with
// every task; a workflow of results.json applications writes none. The entry
// comes from results_json_applications() by application name.
void calc_info_rule_case(World& world, const fs::path& root, bool mixed) {
    // Named, with Application's own results_entry().
    class Named : public Application {
    public:
        explicit Named(std::string name) : Application(Params{}), name_(std::move(name)) {}
        [[nodiscard]] std::string application_name() const override { return name_; }
        void run(const fs::path&) override {}
        [[nodiscard]] nlohmann::json results() const override { return {{"type", "test"}}; }
        [[nodiscard]] std::optional<CalculationOutcome> outcome() const override {
            return CalculationOutcome{true, "computed"};
        }
        void print_parameters(World&) const override {}
    private:
        std::string name_;
    };
    auto first = std::make_shared<Named>("moldft");
    auto second = std::make_shared<Named>(mixed ? "cis" : "molresponse");
    check(first->results_entry() == std::make_pair(std::string("ground_state"), std::string("moldft")),
          "moldft's entry comes from the list");
    check(mixed ? !second->results_entry().has_value()
                : second->results_entry() == std::make_pair(std::string("response"), std::string("molresponse")),
          "an unlisted application has no entry");
    qcapp::Workflow workflow;
    workflow.addDriver(std::make_unique<qcapp::SinglePointDriver>(first));
    workflow.addDriver(std::make_unique<qcapp::SinglePointDriver>(second));
    workflow.run(root.string(), true);
    world.gop.fence();
    const fs::path report = root.string() + ".calc_info.json";
    check(workflow.writes_calc_info() == mixed, "writes_calc_info follows the rule");
    check(fs::exists(report) == mixed, "calc_info.json only with an application without an entry");
    if (mixed && fs::exists(report)) check(read(report).at("tasks").size() == 2, "calc_info.json in full");
    check(workflow.results().at("tasks").size() == 2, "the in-memory aggregate has every task");
}

void decision_cases() {
    iteration::Decision decision;
    decision.action = iteration::Action::complete;
    decision.reason = "saved_metrics_satisfy_request";
    check(CalculationOutcome::from_iteration(decision).complete, "saved completion releases work");
    decision.action = iteration::Action::stop;
    decision.reason = "iteration_limit";
    check(!CalculationOutcome::from_iteration(decision).complete, "cap does not release work");
    for (auto action : {iteration::Action::update, iteration::Action::finish_protocol}) {
        decision.action = action;
        bool rejected = false;
        try { (void)CalculationOutcome::from_iteration(decision); }
        catch (const std::invalid_argument&) { rejected = true; }
        check(rejected, "intermediate actions cannot complete an application");
    }
    RestartMetadata saved;
    saved.converged_for_thresh = 1e-4;
    saved.converged_for_dconv = 1e-3;
    check(saved.is_converged_to(1e-4, 1e-3), "valid precision stamps qualify");
    for (double invalid : {0.0, -1.0, -std::numeric_limits<double>::infinity(),
                           madness::runtime_quiet_nan()}) {
        saved.converged_for_thresh = invalid;
        check(!saved.is_converged_to(1e-4, 1e-3), "invalid threshold cannot qualify");
        saved.converged_for_thresh = 1e-4;
        saved.converged_for_dconv = invalid;
        check(!saved.is_converged_to(1e-4, 1e-3), "invalid density precision cannot qualify");
        saved.converged_for_dconv = 1e-3;
    }
}

void nemo_repeat_case(World& world, const fs::path& root) {
    Params params(world);
    Molecule molecule;
    molecule.add_atom(0.0, 0.0, 0.0, 2.0, 2);
    params.set(molecule);
    auto& cp = params.get<CalculationParameters>();
    cp.set_user_defined_value("xc", std::string("hf"));
    cp.set_user_defined_value("protocol", std::vector<double>{1e-4});
    cp.set_user_defined_value("k", 6);
    cp.set_user_defined_value("econv", 1e-4);
    cp.set_user_defined_value("dconv", 1e-3);
    cp.set_user_defined_value("maxiter", 1);
    cp.set_user_defined_value("save", true);
    cp.set_user_defined_value("prefix", std::string("repeat"));
    class RepeatedNemo : public SCFApplication<nemo_lib> {
    public:
        using SCFApplication<nemo_lib>::SCFApplication;
        void continue_with_more_iterations() {
            params_.get<CalculationParameters>().set_user_defined_value("maxiter", 30);
            params_.get<CalculationParameters>().set_user_defined_value("restart", std::string("auto"));
            calc()->get_calc()->param.set_user_defined_value("maxiter", 30);
            calc()->get_calc()->param.set_user_defined_value("restart", std::string("auto"));
        }
    } app(world, params);
    app.run(root);
    check(!app.outcome()->complete, "first capped Nemo invocation is incomplete");
    app.continue_with_more_iterations();
    app.run(root);
    check(app.outcome()->complete, "same Nemo instance retries at unchanged geometry");
}

void report_failure_case(World& world, const fs::path& root, bool serialization_error = false) {
    const fs::path report = root.string() + ".calc_info.json";
    if (world.rank() == 0) {
        std::ofstream(report) << "{\"previous\":true}";
        if (!serialization_error) fs::create_directory(root.string() + ".calc_info.json.tmp");
    }
    world.gop.fence();
    auto first = std::make_shared<TestApplication>(CalculationOutcome{false, "iteration_limit"}, false, serialization_error);
    auto second = std::make_shared<TestApplication>(CalculationOutcome{true, "computed"});
    qcapp::Workflow workflow;
    workflow.addDriver(std::make_unique<qcapp::SinglePointDriver>(first));
    workflow.addDriver(std::make_unique<qcapp::SinglePointDriver>(second));
    bool failed = false;
    try { workflow.run(root.string()); }
    catch (const qcapp::WorkflowStopped&) { check(false, "write failure hidden by controlled stop"); }
    catch (const std::runtime_error&) { failed = true; }
    check(failed, "report failure reaches every rank");
    check(first->publications == 0 && second->runs == 0, "failure releases no dependent work");
    world.gop.fence();
    check(read(report).at("previous") == true, "failed report replacement preserves old snapshot");
}
} // namespace

int main(int argc, char** argv) {
    const bool repeat_nemo = argc > 1 && std::string(argv[1]) == "--nemo-repeat";
    initialize(argc, argv);
    {
        World world(SafeMPI::COMM_WORLD);
        std::string path;
        if (world.rank() == 0) {
            char name[] = "/tmp/madqc-workflow-XXXXXX";
            const char* created = mkdtemp(name);
            if (created) path = created;
        }
        world.gop.broadcast_serializable(path, 0);
        MADNESS_CHECK_THROW(!path.empty(), "test temporary directory creation failed");
        if (repeat_nemo) {
            startup(world, argc, argv, true);
            nemo_repeat_case(world, fs::path(path) / "nemo");
        } else {
            decision_cases();
            workflow_case(world, fs::path(path) / "complete", true, false);
            workflow_case(world, fs::path(path) / "stopped", false, false);
            workflow_case(world, fs::path(path) / "failed", true, true);
            report_failure_case(world, fs::path(path) / "write-failed");
            report_failure_case(world, fs::path(path) / "serialization-failed", true);
            failure_record_case(world, fs::path(path) / "failed-shared", true);
            recorded_failure_case(world, fs::path(path) / "recorded-shared");
            failure_record_case(world, fs::path(path) / "failed-shared-none", false);
            calc_info_rule_case(world, fs::path(path) / "rule-results-only", false);
            calc_info_rule_case(world, fs::path(path) / "rule-mixed", true);
        }
        world.gop.fence();
        if (world.rank() == 0) fs::remove_all(path);
        world.gop.sum(failures);
    }
    finalize();
    return failures == 0 ? 0 : 1;
}
