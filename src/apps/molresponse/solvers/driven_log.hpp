#pragma once

// The log of a driven response state (step 8.10): two lines when it starts,
// one line per iteration, one line (two above progress) when it is done, and
// one table per pass. Every line names the subworld and the state, so the
// lines of states solved at the same time can be read together. Pure
// formatting: the caller decides what to print and where.
#include <madness/chem/ConvergenceDecision.h>

#include <algorithm>
#include <cstdio>
#include <optional>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

namespace molresponse_v3::driven_log {
namespace it = madness::iteration;

/// "1.2e-04"; "-" for nothing.
inline std::string sci(std::optional<double> value) {
  if (!value) return "-";
  char text[32];
  std::snprintf(text, sizeof text, "%.1e", *value);
  return text;
}
/// "241s", "7.3s" below 10 s.
inline std::string secs(double seconds) {
  char text[32];
  if (seconds < 10.0) std::snprintf(text, sizeof text, "%.1fs", seconds);
  else std::snprintf(text, sizeof text, "%.0fs", seconds);
  return text;
}
inline std::string pad(std::string text, std::size_t width, bool left = true) {
  if (text.size() >= width) return text;
  return left ? text + std::string(width - text.size(), ' ') : std::string(width - text.size(), ' ') + text;
}
/// "g3" in subworld 3; nothing outside subworlds.
inline std::string subworld_tag(int group) { return group < 0 ? std::string() : "g" + std::to_string(group); }
/// "g3 nuc_0_x", or "nuc_0_x" outside subworlds.
inline std::string who(const std::string& tag, const std::string& state) {
  return tag.empty() ? state : tag + " " + state;
}
/// The group of a subworld log prefix "[g3/6 host] "; -1 for none.
inline int group_of_prefix(const std::string& prefix) {
  if (prefix.size() < 3 || prefix[0] != '[' || prefix[1] != 'g') return -1;
  try { return std::stoi(prefix.substr(2)); } catch (...) { return -1; }
}
/// "1e-4 k6".
inline std::string level(const it::Protocol& protocol) {
  char text[32];
  std::snprintf(text, sizeof text, "%.0e", protocol.thresh);
  std::string t = text;
  // 1e-04 -> 1e-4
  if (const auto e = t.find("e-0"); e != std::string::npos) t.erase(e + 2, 1);
  return t + " k" + std::to_string(protocol.k);
}
/// "freq 0", "freq 0.1": the frequency of a static state on its start line.
inline std::string frequency(double w) {
  char text[32];
  std::snprintf(text, sizeof text, "%g", w);
  return std::string("freq ") + text;
}
/// A state's label: the bare name when static, "dipole_x f0.100" otherwise.
inline std::string label(const std::string& name, double w) {
  if (w == 0.0) return name;
  char text[32];
  std::snprintf(text, sizeof text, " f%.3f", w);
  return name + text;
}

/// One iteration's two judged values, from the decision's checks.
struct Values {
  std::optional<double> bsh, dens;
  bool bsh_allowed = false, dens_allowed = false; // above the written target, within the level's floor
  bool met = false;                               // every criterion met
};
inline Values values(const it::IterationMetrics& metrics, const it::Decision& decision,
                     const it::ResolvedSettings& settings) {
  Values v;
  v.met = !decision.checks.empty();
  const auto& state = metrics.states.front();
  const auto value = [&](it::Metric m) -> std::optional<double> {
    const auto found = state.metrics.find(m);
    if (found == state.metrics.end() || found->second.status != it::Availability::measured) return std::nullopt;
    return found->second.value;
  };
  v.bsh = value(it::Metric::bsh_residual);
  v.dens = value(it::Metric::density_change);
  for (const auto& check : decision.checks) {
    if (check.result == it::CheckResult::not_applicable) continue;
    v.met = v.met && check.result == it::CheckResult::met;
  }
  for (const auto& c : settings.criteria) {
    const auto x = c.metric == it::Metric::bsh_residual ? v.bsh : c.metric == it::Metric::density_change ? v.dens
                                                                                                        : std::nullopt;
    const bool allowed = x && *x > c.requested && *x <= c.effective;
    if (c.metric == it::Metric::bsh_residual) v.bsh_allowed = allowed;
    if (c.metric == it::Metric::density_change) v.dens_allowed = allowed;
  }
  return v;
}

/// start  g3 nuc_0_x w=0  level 1e-4 k6  from guess
///        require bsh<=5.0e-04 (relative)  dens<=5.0e-04
inline std::vector<std::string> start_lines(const std::string& tag, const std::string& state, std::optional<double> w,
                                            const it::ResolvedSettings& settings, const std::string& source,
                                            std::size_t limit, bool final_level, bool relative_bsh = true) {
  std::string require = "       require";
  for (const auto& c : settings.criteria) {
    const bool bsh = c.metric == it::Metric::bsh_residual;
    require += std::string("  ") + (bsh ? "bsh" : c.metric == it::Metric::density_change ? "dens"
                                       : c.metric == it::Metric::energy_change ? "dw" : it::metric_name(c.metric)) +
               "<=" + sci(c.effective);
    // Driven states judge the relative residual; excited states the largest.
    std::string note = bsh && relative_bsh ? "relative" : "";
    if (c.effective > c.requested) note += std::string(note.empty() ? "" : "; ") + "floor, written " + sci(c.requested);
    if (!note.empty()) require += " (" + note + ")";
  }
  require += "  at most " + std::to_string(limit) + " its" + (final_level ? "" : " here");
  return {"start  " + who(tag, state) + (w ? " " + frequency(*w) : std::string()) + "  level " + level(settings.protocol) +
              (final_level ? " (final)" : "") + "  from " + source,
          require};
}

/// g3 nuc_0_x  it  1  bsh 8.1e-01  dens 3.2e-01  15.9s  met
inline std::string iteration_line(const std::string& tag, const std::string& state, std::size_t iteration,
                                  const Values& v, double seconds, bool no_response, const std::string& mark) {
  std::string line = who(tag, state) + "  it " + pad(std::to_string(iteration), 2, false) + "  bsh " + sci(v.bsh) +
                     (v.bsh_allowed ? "*" : " ") + " dens " + pad(sci(v.dens), 7, false) + (v.dens_allowed ? "*" : " ") +
                     " " + pad(secs(seconds), 6, false);
  if (no_response) line += "  no response";
  if (!mark.empty()) line += "  " + mark;
  return line;
}

/// The outcome of a level's solve, in words, and why a level ended where
/// values above their written targets were allowed.
inline std::string outcome(const it::Decision& decision, std::size_t limit) {
  switch (decision.action) {
  case it::Action::complete: return "met";
  case it::Action::finish_protocol:
    return decision.reason == "iteration_limit" ? "next level, at the limit (" + std::to_string(limit) + ")"
                                                : "next level";
  case it::Action::stop:
    return decision.reason == "iteration_limit"
               ? "stopped at the limit (" + std::to_string(limit) + "); saved, the next launch resumes it"
               : "stopped: " + decision.reason;
  case it::Action::update: break;
  }
  return decision.reason;
}

/// done   g3 nuc_0_x  15 its  241s  next level
/// `evaluations` counts the level over all launches (updates + 1, as the pass
/// table); a resumed state adds "(N this launch)".
inline std::string done_line(const std::string& tag, const std::string& state, std::size_t evaluations,
                             double seconds, const std::string& outcome, const std::string& note = {},
                             std::optional<std::size_t> this_launch = std::nullopt) {
  // A state built, not iterated (or reused untouched) has no count.
  std::string line = "done   " + who(tag, state) + "  ";
  if (evaluations > 0)
    line += std::to_string(evaluations) + " its" +
            (this_launch ? " (" + std::to_string(*this_launch) + " this launch)" : std::string()) + "  ";
  line += secs(seconds) + "  " + outcome;
  if (!note.empty()) line += "  (" + note + ")";
  return line;
}
/// "* above the written target, within the floor of the level"
inline std::string allowed_note(const Values& v) {
  if (!v.bsh_allowed && !v.dens_allowed) return {};
  return "* above the written target, within the floor of this level";
}

/// An excited-state set's iteration: the largest value of each metric over
/// its roots, and how many roots met every criterion.
struct SetValues {
  std::optional<double> bsh, dens, dw;
  std::size_t met = 0, roots = 0;
};
inline SetValues set_values(const it::IterationMetrics& metrics, const it::Decision& decision) {
  SetValues v;
  const auto larger = [](std::optional<double>& into, const it::MetricValue& m) {
    if (m.status == it::Availability::measured && m.value) into = into ? std::max(*into, *m.value) : *m.value;
  };
  for (const auto& root : metrics.states) {
    ++v.roots;
    for (const auto& [metric, value] : root.metrics) {
      if (metric == it::Metric::bsh_residual) larger(v.bsh, value);
      if (metric == it::Metric::density_change) larger(v.dens, value);
      if (metric == it::Metric::energy_change) larger(v.dw, value);
    }
    bool met = false, any = false;
    for (const auto& check : decision.checks) {
      if (check.subject != root.id || check.result == it::CheckResult::not_applicable) continue;
      met = (any ? met : true) && check.result == it::CheckResult::met;
      any = true;
    }
    if (any && met) ++v.met;
  }
  return v;
}
/// es:full_n4  it  3  bsh 1.2e-02  dens 3.0e-03  dw 1.0e-05  roots met 2/4  12.3s
inline std::string set_iteration_line(const std::string& tag, const std::string& state, std::size_t iteration,
                                      const SetValues& v, double seconds, const std::string& mark) {
  std::string line = who(tag, state) + "  it " + pad(std::to_string(iteration), 2, false) + "  bsh " + sci(v.bsh) +
                     "  dens " + pad(sci(v.dens), 7, false) + "  dw " + pad(sci(v.dw), 7, false) + "  roots met " +
                     std::to_string(v.met) + "/" + std::to_string(v.roots) + " " + pad(secs(seconds), 6, false);
  if (!mark.empty()) line += "  " + mark;
  return line;
}

/// "       eval 198s  update 5s  save 2s  other 36s"
inline std::string timing_line(const std::vector<std::pair<std::string, double>>& parts) {
  std::string line = "      ";
  for (const auto& [name, seconds] : parts) line += " " + name + " " + secs(seconds) + " ";
  while (!line.empty() && line.back() == ' ') line.pop_back();
  return line;
}

/// A scheduler node id as the log names the state: "fd:nuc_0_x@f0.00000" ->
/// "nuc_0_x", "fd:dipole_x@f0.10000" -> "dipole_x f0.100",
/// "vbc:dipole_x__nuc_0_x@f0.00000_f0.00000" -> "vbc:dipole_x__nuc_0_x",
/// "vbc:dipole_x__dipole_y@f0.10000_f0.10000" -> "vbc:dipole_x__dipole_y f0.100_0.100".
inline std::string short_id(std::string id) {
  if (id.rfind("fd:", 0) == 0) id.erase(0, 3);
  const auto at = id.find('@');
  if (at == std::string::npos) return id;
  std::string head = id.substr(0, at), tail = id.substr(at + 1), frequencies;
  bool all_static = true;
  std::size_t start = 0;
  while (start <= tail.size()) {
    const auto end = tail.find('_', start);
    const auto part = tail.substr(start, end == std::string::npos ? std::string::npos : end - start);
    if (part.size() < 2 || part[0] != 'f') return id;
    double w = 0.0;
    try { w = std::stod(part.substr(1)); } catch (...) { return id; }
    if (w != 0.0) all_static = false;
    char text[32];
    std::snprintf(text, sizeof text, "%.3f", w);
    frequencies += (frequencies.empty() ? "" : "_") + std::string(text);
    if (end == std::string::npos) break;
    start = end + 1;
  }
  return all_static ? head : head + " f" + frequencies;
}

/// One row of a pass table.
struct PassRow {
  std::string state;
  std::string subworld; // "g0", or "-" outside subworlds
  std::optional<std::size_t> evaluations;
  double seconds = 0.0;
  std::optional<double> bsh, dens;
  std::string outcome;
};
/// pass 0  level 1e-4 k6  wall 612s  6 subworlds  busy 54%
/// state      sub  its   wall  bsh       dens      outcome
inline void write_pass_table(std::ostream& os, int pass, const it::Protocol& protocol, double wall, int subworlds,
                             std::optional<double> busy, const std::vector<PassRow>& rows) {
  os << "pass " << pass << "  level " << level(protocol) << "  wall " << secs(wall) << "  ";
  if (subworlds > 0) {
    os << subworlds << " subworlds";
    if (busy) os << "  busy " << static_cast<int>(*busy * 100.0 + 0.5) << "%";
  } else os << "no subworlds";
  os << "\n";
  std::size_t width = 5;
  for (const auto& row : rows) width = std::max(width, row.state.size());
  const bool sub = subworlds > 0;
  os << pad("state", width + 2) << (sub ? pad("sub", 5) : std::string()) << pad("its", 4, false) << pad("wall", 7, false) << "  "
     << pad("bsh", 9) << " " << pad("dens", 9) << " outcome\n";
  for (const auto& row : rows)
    os << pad(row.state, width + 2) << (sub ? pad(row.subworld, 5) : std::string())
       << pad(row.evaluations ? std::to_string(*row.evaluations) : "-", 4, false) << pad(secs(row.seconds), 7, false)
       << "  " << pad(sci(row.bsh), 9) << " " << pad(sci(row.dens), 9) << " " << row.outcome << "\n";
  os.flush();
}

} // namespace molresponse_v3::driven_log
