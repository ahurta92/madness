#pragma once

// Protocol levels identified by value, and what a saved generation says about
// its protocol level (DESIGN B5, B6). The planner that uses them is LadderPlanner.h.
//
// Rules (Adrian, 2026-10-21):
//   - Protocol levels are matched by value (thresh, k), never by position, so a changed
//     protocol list still works.
//   - A finished protocol level is never redone: it has already given all the accuracy
//     it can. Continue at the first requested protocol level tighter than it.
//   - An unfinished protocol level continues at the first requested protocol level at least as
//     tight as it (normally the same protocol level).
//   - maxiter is per run (B5, D-007): a resumed protocol level gets maxiter iterations
//     again. The iterations already spent at the protocol level are recorded, not
//     compared against the cap.

#include <madness/chem/ConvergenceSettings.h>

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iomanip>
#include <sstream>
#include <string>
#include <vector>

namespace madness::scf_continuation {

/// One protocol level of a protocol ladder, identified by value.
using ProtocolLevel = iteration::Protocol;

/// Thresholds come from decks and JSON; equal to this relative tolerance
/// means the same protocol level.
inline constexpr double same_thresh_tolerance = 1e-9;

[[nodiscard]] inline bool same_protocol_level(const ProtocolLevel& left, const ProtocolLevel& right) {
  return left.k == right.k
         && std::abs(left.thresh - right.thresh)
                <= same_thresh_tolerance * std::abs(right.thresh);
}

/// `candidate` is tighter than `reference`: a smaller threshold (k follows
/// the threshold).
[[nodiscard]] inline bool tighter(const ProtocolLevel& candidate,
                                  const ProtocolLevel& reference) {
  return candidate.thresh < reference.thresh
         && !same_protocol_level(candidate, reference);
}

/// How a protocol level ended (B5); defined beside protocol_level_exit, which decides it.
using ProtocolLevelStop = convergence::StopReason;
using convergence::to_string;

[[nodiscard]] inline ProtocolLevelStop protocol_level_stop_from_string(const std::string& text) {
  return convergence::stop_reason_from_string(text);
}

/// What the saved generation says about the protocol level it was produced at.
struct SavedProtocolLevel {
  ProtocolLevel protocol_level;
  int iterations_at_protocol_level = 0; ///< all runs, not only the last one
  ProtocolLevelStop stop = ProtocolLevelStop::in_progress;
};

namespace detail {
inline std::string describe(std::size_t index, const ProtocolLevel& protocol_level) {
  std::ostringstream text;
  text << "protocol level " << index + 1 << " (thresh " << std::setprecision(0)
       << std::scientific << protocol_level.thresh << ", k " << protocol_level.k << ")";
  return text.str();
}
} // namespace detail

} // namespace madness::scf_continuation
