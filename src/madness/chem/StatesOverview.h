#pragma once

// One overview of every saved state in a run folder, read from the binary
// records in the states' archive folders (NodeArchive.h). For people and
// scripts only: `madqc --states=<run folder>` prints it, and madqc writes it
// to <run>/states.json at the end of a launch. The code never reads
// states.json; a restart reads each node's archive/record.cbor.
//
// Reading changes nothing: an interrupted save is reported, not finished or
// discarded. No MADNESS runtime, MPI or lock; the caller picks one process.
#include <madness/chem/NodeArchive.h>
#include <madness/chem/MetricRecords.h>

#include <algorithm>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <map>
#include <nlohmann/json.hpp>
#include <optional>
#include <sstream>
#include <string>
#include <vector>

namespace madness::iteration {

/// One node folder under states/ or seeds/ and what it holds.
struct SavedStateEntry {
    std::string state;   ///< the folder, relative to the run folder (states/ground_state)
    std::string status;  ///< saved, interrupted, earlier_layout, unreadable, no_save
    std::string note;    ///< for a status other than saved: what the next launch does
    std::optional<NodeDescription> record;  ///< the saved record, when one is readable
};

namespace overview_detail {
namespace fs = std::filesystem;
inline bool present(const fs::path& p) { return fs::exists(fs::symlink_status(p)); }
// A node folder: it holds an archive (or a save's temporary name), a history,
// or the description of the earlier layout.
inline bool node_folder(const fs::path& folder) {
    for (const auto* name : {"archive", "archive.new", "archive.old", "archive.staging", "history.jsonl",
                             "description.json"})
        if (present(folder / name)) return true;
    return false;
}
inline void collect(const fs::path& run, const fs::path& folder, std::vector<fs::path>& found) {
    if (!fs::is_directory(folder)) return;
    if (node_folder(folder)) {
        found.push_back(folder.lexically_relative(run));
        return;
    }
    std::vector<fs::path> children;
    for (const auto& entry : fs::directory_iterator(folder))
        if (entry.is_directory()) children.push_back(entry.path());
    std::sort(children.begin(), children.end());
    for (const auto& child : children) collect(run, child, found);
}
} // namespace overview_detail

/// The node folder `relative` of run folder `run`, read without changing it.
inline SavedStateEntry inspect_saved_state(const std::filesystem::path& run, const std::filesystem::path& relative) {
    namespace fs = std::filesystem;
    using overview_detail::present;
    const auto folder = run / relative;
    SavedStateEntry entry{relative.generic_string(), "saved", {}, read_saved_record(folder)};
    const bool interrupted = present(folder / "archive.new") || present(folder / "archive.old") ||
                             present(folder / "archive.staging");
    if (interrupted) {
        entry.status = "interrupted";
        if (fs::is_regular_file(record_file(folder / "archive.new"))) {
            // The committed save is what the next launch finds; show its record.
            try {
                entry.record = read_record(record_file(folder / "archive.new"));
            } catch (const std::exception&) {}
            entry.note = "a complete new save is not yet swapped in; the next launch finishes it";
        } else {
            entry.note = "a save was interrupted before it was complete; the next launch discards it";
        }
    } else if (earlier_layout(folder)) {
        entry.status = "earlier_layout";
        entry.note = "saved by an earlier version (description.json); not read, solved again";
    } else if (!entry.record && fs::is_directory(folder / "archive")) {
        entry.status = "unreadable";
        entry.note = "the archive has no readable record";
    } else if (!entry.record) {
        entry.status = "no_save";
        entry.note = "no save yet";
    }
    return entry;
}

/// Every node folder under <run>/states and <run>/seeds, in path order.
inline std::vector<SavedStateEntry> list_saved_states(const std::filesystem::path& run) {
    std::vector<std::filesystem::path> folders;
    for (const auto* top : {"states", "seeds"}) overview_detail::collect(run, run / top, folders);
    std::vector<SavedStateEntry> entries;
    for (const auto& folder : folders) entries.push_back(inspect_saved_state(run, folder));
    return entries;
}

/// True when the run folder has a states/ or seeds/ folder.
inline bool has_saved_states(const std::filesystem::path& run) {
    return std::filesystem::is_directory(run / "states") || std::filesystem::is_directory(run / "seeds");
}

inline constexpr int states_overview_version = 1;

/// The overview as JSON: the form of states.json and of `madqc --states --json`.
inline nlohmann::json states_overview(const std::filesystem::path& run, const std::vector<SavedStateEntry>& entries) {
    nlohmann::json states = nlohmann::json::array();
    for (const auto& e : entries) {
        nlohmann::json item{{"state", e.state}, {"status", e.status}};
        if (!e.note.empty()) item["note"] = e.note;
        item["record"] = e.record ? madness::saved_state::records::finite_or_null(description_record(*e.record))
                                  : nlohmann::json(nullptr);
        states.push_back(std::move(item));
    }
    return {{"version", states_overview_version},
            {"note", "For information only: madqc never reads this file. A restart reads the binary record in "
                     "each state's archive folder (archive/record.cbor). Generated from those records; "
                     "`madqc --states=<run folder>` prints the same."},
            {"run_folder", std::filesystem::absolute(run).lexically_normal().string()},
            {"states", std::move(states)}};
}

namespace overview_detail {
inline std::string scientific(double value) {
    char text[32];
    std::snprintf(text, sizeof text, "%.1e", value);
    return text;
}
inline std::string short_metric(const std::string& name) {
    static const std::map<std::string, std::string> names{{"bsh_residual", "bsh"}, {"density_change", "dens"},
                                                          {"energy_change", "dE"}, {"kinetic_change", "dT"}};
    const auto found = names.find(name);
    return found == names.end() ? name : found->second;
}
// The largest measured value of each metric over the saved states, and the
// energy of a saved ground state or virtuals.
inline std::string measurements(const NodeDescription& d) {
    std::vector<std::pair<std::string, double>> largest;
    for (const auto& m : d.metrics) {
        if (m.value("status", std::string()) != "measured" || !m.contains("value") || !m.at("value").is_number())
            continue;
        const auto name = m.value("metric", std::string());
        const double value = m.at("value").get<double>();
        auto found = std::find_if(largest.begin(), largest.end(), [&](const auto& p) { return p.first == name; });
        if (found == largest.end()) largest.emplace_back(name, value);
        else if (value > found->second) found->second = value;
    }
    std::string text;
    if (d.details.is_object() && d.details.contains("energy") && d.details.at("energy").is_number()) {
        char energy[40];
        std::snprintf(energy, sizeof energy, "E %.8f", d.details.at("energy").get<double>());
        text = energy;
    }
    for (const auto& [name, value] : largest)
        text += (text.empty() ? "" : "  ") + short_metric(name) + " " + scientific(value);
    return text.empty() ? "-" : text;
}
inline std::string level(const Protocol& p) { return scientific(p.thresh) + " k" + std::to_string(p.k); }
} // namespace overview_detail

/// The overview as a table for people.
inline std::string states_table(const std::filesystem::path& run, const std::vector<SavedStateEntry>& entries) {
    using namespace overview_detail;
    const std::vector<std::string> header{"state", "kind", "level", "updates", "measurements", "saved at"};
    std::vector<std::vector<std::string>> rows;
    for (const auto& e : entries) {
        std::vector<std::string> row{e.state, "-", "-", "-", "-", "-"};
        if (e.record) {
            row[1] = e.record->kind;
            row[2] = level(e.record->protocol);
            row[3] = std::to_string(e.record->updates_at_protocol);
            row[4] = measurements(*e.record);
            row[5] = e.record->saved_at;
        }
        rows.push_back(std::move(row));
    }
    std::vector<std::size_t> width(header.size());
    for (std::size_t c = 0; c < header.size(); ++c) {
        width[c] = header[c].size();
        for (const auto& row : rows) width[c] = std::max(width[c], row[c].size());
    }
    std::ostringstream out;
    out << "Saved states in " << std::filesystem::absolute(run).lexically_normal().string()
        << " (read from each state's archive; nothing is changed)\n";
    if (entries.empty()) {
        out << "  none\n";
        return out.str();
    }
    const auto line = [&](const std::vector<std::string>& cells) {
        std::string text;
        for (std::size_t c = 0; c < cells.size(); ++c)
            text += cells[c] + (c + 1 < cells.size() ? std::string(width[c] - cells[c].size() + 2, ' ') : "");
        out << text << '\n';
    };
    line(header);
    for (std::size_t i = 0; i < rows.size(); ++i) {
        line(rows[i]);
        if (entries[i].status != "saved") out << "    " << entries[i].status << ": " << entries[i].note << '\n';
    }
    return out.str();
}

/// Write <run>/states.json from the archives (replaced whole, never appended).
inline void write_states_file(const std::filesystem::path& run) {
    const auto file = run / "states.json", staged = run / "states.json.tmp";
    {
        std::ofstream out(staged);
        out.exceptions(std::ios::failbit | std::ios::badbit);
        out << states_overview(run, list_saved_states(run)).dump(2) << '\n';
    }
    std::filesystem::rename(staged, file);
}

} // namespace madness::iteration
