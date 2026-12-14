#pragma once

// One node's saved states in one fixed folder. A seed (kind "seed") uses the
// same layout for a starting guess that came from elsewhere: it has no history,
// no metrics, and a solve never writes it.
//   <folder>/archive/             the functions, written and read by the caller,
//   <folder>/archive/record.cbor  and the node's record: what a restart needs,
//                                 measurements, never verdicts (binary CBOR)
//   <folder>/history.jsonl        per-update rows; appended by the caller, never touched here
// The code reads only the binary archive and its record. Nothing human-readable
// (history.jsonl, the run folder's states.json, results.json) decides anything.
// A save replaces the functions and the record together: they are one folder.
// No MADNESS runtime, MPI or lock: the caller chooses the one process that
// touches the folder.
// Known limit: no fsync; a save survives the process dying, not a power loss.
#include <madness/chem/MetricRecords.h>
#include <madness/chem/IterationMetrics.h>
#include <algorithm>
#include <chrono>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <cstdint>
#include <functional>
#include <iterator>
#include <nlohmann/json.hpp>
#include <optional>
#include <string>
#include <vector>

namespace madness::iteration {

// What a restart needs to know about a saved node. No target, no converged
// flag, no launch identifier, no generation.
struct NodeDescription {
    std::string kind;                    // ground_state, virtuals, driven, excited_set, second_order, seed
    Protocol protocol;                   // the level the states were saved at
    std::size_t updates_at_protocol = 0;
    nlohmann::json settings;             // what must match: the molecule and the model, never tolerances
    nlohmann::json metrics;              // node_metrics(...) of the saved states
    nlohmann::json lineage;              // what the node was computed from; empty for the ground state
    std::string saved_at;                // UTC; filled by save when empty
    std::string code_version;
    bool level_finished = false;         // saved at the end of its level, not at a stop; never decides reuse
    nlohmann::json details;              // the application's facts about its archive (counts, writers)
    bool operator==(const NodeDescription&) const = default;
};

inline bool node_kind(const std::string& kind) {
    return kind == "ground_state" || kind == "virtuals" || kind == "driven" || kind == "excited_set" ||
           kind == "second_order" || kind == "seed";
}

inline nlohmann::json description_record(const NodeDescription& d) {
    return {{"kind", d.kind}, {"protocol", madness::saved_state::records::protocol_record(d.protocol)},
            {"updates_at_protocol", d.updates_at_protocol}, {"settings", d.settings}, {"metrics", d.metrics},
            {"lineage", d.lineage}, {"saved_at", d.saved_at}, {"code_version", d.code_version},
            {"level_finished", d.level_finished}, {"details", d.details}};
}

// Throws on a malformed record.
inline NodeDescription read_description(const nlohmann::json& r) {
    namespace records = madness::saved_state::records;
    NodeDescription d{r.at("kind"), records::read_protocol(r.at("protocol")),
                      records::count(r.at("updates_at_protocol")), r.at("settings"), r.at("metrics"),
                      r.at("lineage"), r.at("saved_at"), r.at("code_version"), r.at("level_finished"),
                      r.at("details")};
    records::require(node_kind(d.kind), "unknown node kind: " + d.kind);
    records::require(d.metrics.is_array(), "node metrics must be an array");
    return d;
}

// The record file inside a node's archive folder. A writer never writes a file
// of this name.
inline constexpr const char* record_name = "record.cbor";
inline std::filesystem::path record_file(const std::filesystem::path& archive) { return archive / record_name; }
inline constexpr const char* record_format = "madness node record";
inline constexpr int record_version = 1;

// The record as written: description_record in an envelope that names the
// format and its version, encoded as CBOR (RFC 8949) by nlohmann::json. A double
// is kept bit for bit. A non-finite number is written as null first (AGENTS.md).
inline std::vector<std::uint8_t> record_bytes(const NodeDescription& d) {
    return nlohmann::json::to_cbor(nlohmann::json{
        {"format", record_format}, {"version", record_version},
        {"record", madness::saved_state::records::finite_or_null(description_record(d))}});
}
// Throws when the file is missing, is not a record of this version, or is malformed.
inline NodeDescription read_record(const std::filesystem::path& file) {
    std::ifstream in(file, std::ios::binary);
    madness::saved_state::records::require(bool(in), "no node record: " + file.string());
    const std::vector<std::uint8_t> bytes{std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
    const auto envelope = nlohmann::json::from_cbor(bytes);
    madness::saved_state::records::require(envelope.is_object() && envelope.value("format", "") == record_format &&
                                               envelope.value("version", 0) == record_version,
                                           "not a node record of version " + std::to_string(record_version) +
                                               ": " + file.string());
    return read_description(envelope.at("record"));
}
inline void write_record(const std::filesystem::path& file, const NodeDescription& d) {
    const auto bytes = record_bytes(d);
    std::ofstream out(file, std::ios::binary);
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out.write(reinterpret_cast<const char*>(bytes.data()), static_cast<std::streamsize>(bytes.size()));
    out.close();
}

// The record of the saved state in `folder`, read without changing anything
// there (no interrupted save is finished or discarded). Nothing when it is
// missing or unreadable.
inline std::optional<NodeDescription> read_saved_record(const std::filesystem::path& folder) {
    try {
        return read_record(record_file(folder / "archive"));
    } catch (const std::exception&) {
        return std::nullopt;
    }
}

// A folder saved by an earlier version: its record was description.json beside
// archive/, and archive/ holds no record. Such a save is never read; the next
// save replaces it. Not a migration: the state is solved again.
inline bool earlier_layout(const std::filesystem::path& folder) {
    namespace fs = std::filesystem;
    return fs::exists(fs::symlink_status(folder / "description.json")) &&
           !fs::is_regular_file(record_file(folder / "archive"));
}
// Why such a folder has no save to start from, for a start line.
inline std::string earlier_layout_note(const std::string& shown) {
    return shown + " was saved by an earlier version (description.json beside archive/), whose saves are not read";
}

// The measurements in the form records::measurements writes, with each
// comparison reduced to the level and subject it compared with: the task it
// came from is not stored, and stored_metrics rebinds it.
inline nlohmann::json node_metrics(const IterationMetrics& metrics,
                                   const std::map<Metric, std::string>& definitions) {
    auto entries = madness::saved_state::records::measurements(metrics, definitions);
    for (auto& entry : entries)
        if (entry.contains("comparison")) {
            const auto& c = entry.at("comparison");
            entry["comparison"] = nlohmann::json{{"protocol", c.at("protocol")}, {"subject", c.at("subject")}};
        }
    return entries;
}

// The stored measurements as measured values of `as_task` (its task and
// context), at the saved level after `updates_at_protocol` updates. A stored
// comparison at the same level is taken as the update before; with no update
// at the level it cannot be, and the change check then finds no comparison.
inline IterationMetrics stored_metrics(const NodeDescription& description, const IterationInfo& as_task) {
    namespace records = madness::saved_state::records;
    IterationMetrics result;
    result.info = {as_task.task_id, description.protocol, description.updates_at_protocol, as_task.context_id};
    const auto& info = result.info;
    for (const auto& entry : description.metrics) {
        const auto id = entry.at("subject").get<std::string>();
        auto state = std::find_if(result.states.begin(), result.states.end(),
                                  [&](const StateMetrics& s) { return s.id == id; });
        if (state == result.states.end()) state = result.states.insert(result.states.end(), StateMetrics{id, {}, {}});
        const auto status = entry.at("status").get<std::string>();
        MetricValue m = status == "measured"       ? MetricValue::measured(entry.at("value").get<double>())
                      : status == "invalid"        ? MetricValue::invalid(entry.at("reason"))
                      : status == "not_applicable" ? MetricValue::not_applicable(entry.at("reason"))
                                                   : MetricValue::unavailable(entry.at("reason"));
        if (entry.contains("scale")) {
            const auto& scale = entry.at("scale");
            if (scale.at("status") == "measured") m.scale = Scale::measured(scale.at("value"));
            else m.scale.reason = scale.at("reason");
        }
        if (entry.contains("comparison")) {
            const auto& c = entry.at("comparison");
            const auto level = records::read_protocol(c.at("protocol"));
            const auto before = level != info.protocol ? 0 : info.iteration > 0 ? info.iteration - 1 : info.iteration;
            m.comparison = Comparison{info.task_id, level, before, c.at("subject").get<std::string>()};
        }
        const auto e = entry.value("evidence", nlohmann::json::object());
        const auto number = [&](const char* key) {
            return e.contains(key) ? std::optional<double>(e.at(key).get<double>()) : std::nullopt;
        };
        m.evidence = {number("current"), number("previous"), number("current_norm"), number("previous_norm"), {},
                      e.contains("limiting_id") ? std::optional(e.at("limiting_id").get<std::string>()) : std::nullopt};
        for (const auto& c : e.value("components", nlohmann::json::array()))
            m.evidence.components.push_back({c.at("id"), c.at("residual_norm"),
                c.contains("function_norm") ? std::optional(c.at("function_norm").get<double>()) : std::nullopt});
        state->metrics[metric_from_name(entry.at("metric"))] = std::move(m);
    }
    return result;
}

// The seed's record in `folder`, read without changing anything there: unlike
// Node::inspect it finishes no interrupted save, since a solve never writes a
// seed. Nothing when it is missing, unreadable or not a seed.
inline std::optional<NodeDescription> inspect_seed(const std::filesystem::path& folder) {
    auto d = read_saved_record(folder);
    if (!d || d->kind != "seed") return std::nullopt;
    return d;
}

class Node {
public:
    explicit Node(std::filesystem::path folder) : folder_(std::move(folder)) {}

    // True when the archive folder holds a readable record.
    bool exists() const { return inspect().has_value(); }

    // Finishes or discards an interrupted save, then reads the record in the
    // archive folder and nothing else. Nothing when it is missing or unreadable.
    std::optional<NodeDescription> inspect() const {
        recover();
        return read_saved_record(folder_);
    }

    // Replace the saved states. `write_archive` is given an empty folder; if it
    // throws, the previous save is intact. The record, renamed to its final
    // name inside the new archive folder once complete, is the commit point:
    // from then on the save finishes, here or in the next inspect.
    void save(NodeDescription description,
              const std::function<void(const std::filesystem::path&)>& write_archive) {
        namespace fs = std::filesystem;
        namespace records = madness::saved_state::records;
        records::require(node_kind(description.kind), "unknown node kind: " + description.kind);
        if (description.saved_at.empty()) description.saved_at = utc_now();
        fs::create_directories(folder_);
        recover();
        const auto fresh = folder_ / "archive.new";
        const auto staged = fresh / (std::string(record_name) + ".tmp");
        try {
            fs::create_directory(fresh);
            write_archive(fresh);
            records::require(!fs::exists(fs::symlink_status(record_file(fresh))) &&
                                 !fs::exists(fs::symlink_status(staged)),
                             std::string("an archive writer wrote the record's name: ") + record_name);
            write_record(staged, description);
        } catch (...) {
            std::error_code ignored;
            fs::remove_all(fresh, ignored);
            throw;
        }
        fs::rename(staged, record_file(fresh));
        recover();
    }

    std::filesystem::path archive() const { return folder_ / "archive"; }
    std::filesystem::path history() const { return folder_ / "history.jsonl"; }

private:
    // With a committed new archive (its record in place): swap it in. Then
    // remove every temporary name, and, once the archive holds a record, the
    // description files of the earlier layout. Never touches history.
    void recover() const {
        namespace fs = std::filesystem;
        const auto fresh = folder_ / "archive.new", old = folder_ / "archive.old";
        if (fs::is_regular_file(record_file(fresh))) {
            fs::remove_all(old);
            if (fs::exists(archive())) fs::rename(archive(), old);
            fs::rename(fresh, archive());
        }
        fs::remove_all(old);
        fs::remove_all(fresh);
        if (fs::is_regular_file(record_file(archive())))
            for (const auto* name : {"description.json", "description.json.new", "description.json.tmp"})
                fs::remove(folder_ / name);
    }

    static std::string utc_now() {
        const auto now = std::chrono::system_clock::to_time_t(std::chrono::system_clock::now());
        std::tm utc{};
        gmtime_r(&now, &utc);
        char text[32];
        std::strftime(text, sizeof text, "%Y-%m-%dT%H:%M:%SZ", &utc);
        return text;
    }

    std::filesystem::path folder_;
};

} // namespace madness::iteration
