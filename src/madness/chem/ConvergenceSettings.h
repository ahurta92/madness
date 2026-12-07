#pragma once

// How a protocol level ends: the stop reasons and the one function that orders
// the exits (converged, iteration limit, stall). The engine supplies its
// verdicts; the function decides. The convergence targets themselves are
// resolved and judged in ConvergenceDecision.h.
//
// Pure: no World, MPI, archives or solver state.

#include <cstdint>
#include <optional>
#include <string>

namespace madness::convergence {

/// A key still registered in the dft and response blocks so that a deck
/// writing it gets a clear answer: the SCF-owned dft block and the response
/// block refuse it as retired, and engines that read the dft block on their
/// own accept only `true` (the engine check decides). Written targets never
/// decide convergence on their own any more.
inline constexpr const char* use_default_criteria_key
    = "convergence.use_default_criteria";

/// How a protocol level ended: one of the three exits, or not yet
/// (`in_progress`). The strings are those saved in node records.
enum class StopReason : std::uint8_t {
  in_progress,
  converged,
  stalled,
  iteration_limit
};

[[nodiscard]] inline const char* to_string(StopReason stop) {
  switch (stop) {
  case StopReason::converged:
    return "converged";
  case StopReason::stalled:
    return "stalled";
  case StopReason::iteration_limit:
    return "iteration_limit";
  case StopReason::in_progress:
    break;
  }
  return "in_progress";
}

[[nodiscard]] inline StopReason
stop_reason_from_string(const std::string& text) {
  if (text == "converged")
    return StopReason::converged;
  if (text == "stalled")
    return StopReason::stalled;
  if (text == "iteration_limit")
    return StopReason::iteration_limit;
  return StopReason::in_progress;
}

/// One sample at an engine's save boundary, as verdicts and counts: engines
/// compare live state; everything outside takes verdicts.
struct ProtocolLevelSample {
  bool engine_check_passed = false;
  bool stall_detected = false;
  int iterations_at_protocol_level = 0; ///< in this run, this sample included
  int cap = 0;                ///< maxiter at this protocol level, per run
  int forced_iterations = 0;  ///< fixed iteration count; 0: off (no input sets it)
  bool final_protocol = true; ///< false: consume the full intermediate allowance
};

/// Intermediate protocols consume their full cap before reporting the
/// convergence verdict. Final protocols stop on the engine check, then the
/// cap, then the optional stall exit.
/// Forced iterations (the trajectory-study control) run exactly that many:
/// no exit before, and at the last one converged or iteration limit; the
/// stall is ignored. Divergence is the engine's validity check, made before.
[[nodiscard]] inline StopReason protocol_level_exit(const ProtocolLevelSample& sample) {
  const bool decided = sample.engine_check_passed;
  if (sample.forced_iterations > 0) {
    if (sample.iterations_at_protocol_level < sample.forced_iterations)
      return StopReason::in_progress;
    return decided ? StopReason::converged : StopReason::iteration_limit;
  }
  if (!sample.final_protocol) {
    if (sample.iterations_at_protocol_level < sample.cap)
      return StopReason::in_progress;
    return decided ? StopReason::converged : StopReason::iteration_limit;
  }
  if (decided)
    return StopReason::converged;
  if (sample.iterations_at_protocol_level >= sample.cap)
    return StopReason::iteration_limit;
  if (sample.stall_detected)
    return StopReason::stalled;
  return StopReason::in_progress;
}

} // namespace madness::convergence

// The shared convergence decision (resolve, limits, decide) lives in
// ConvergenceDecision.h. Input keys it retired fail with a migration message.
namespace madness::iteration {
inline std::optional<std::string> retired_convergence_input(const std::string& key) {
    if (key == "convergence.criteria")
        return "convergence.criteria has been retired: the criteria are now the application's defaults "
               "plus every metric with a written target (convergence.<metric>)";
    if (key.starts_with("convergence.") && key.ends_with(".relative"))
        return key + " has been retired: the limit rule belongs to the application; "
               "write only the target, convergence.<metric>";
    return std::nullopt;
}
} // namespace madness::iteration
