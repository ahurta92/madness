// How a protocol level ends: protocol_level_exit and the stop-reason
// spellings in ConvergenceSettings.h. No MPI, no files.

#include <madness/chem/ConvergenceSettings.h>

#include <iostream>
#include <string>
#include <vector>

namespace {
using namespace madness::convergence;

int failures = 0;
void check(bool ok, const std::string& what) {
  if (!ok) {
    ++failures;
    std::cerr << "FAILED: " << what << '\n';
  }
}

} // namespace

int main() {
  // protocol_level_exit orders the exits once. Each row: engine check, stall,
  // iterations this run, cap, forced, expected exit.
  constexpr auto none = StopReason::in_progress;
  constexpr auto conv = StopReason::converged;
  constexpr auto stall = StopReason::stalled;
  constexpr auto cap = StopReason::iteration_limit;
  struct ExitCase {
    const char* name;
    ProtocolLevelSample sample;
    StopReason expected;
  };
  const std::vector<ExitCase> exits = {
      {"nothing yet", {false, false, 3, 30, 0}, none},
      {"engine check passes", {true, false, 3, 30, 0}, conv},
      {"cap reached", {false, false, 30, 30, 0}, cap},
      {"beyond the cap", {false, false, 31, 30, 0}, cap},
      {"stall", {false, true, 5, 30, 0}, stall},
      {"converged and cap: converged", {true, false, 30, 30, 0}, conv},
      {"converged and stall: converged", {true, true, 5, 30, 0}, conv},
      {"cap and stall: iteration limit", {false, true, 30, 30, 0}, cap},
      {"forced: no exit before N even if converged", {true, false, 2, 30, 5}, none},
      {"forced: no exit before N on a stall", {false, true, 2, 30, 5}, none},
      {"forced: the cap does not end it early", {false, false, 3, 3, 5}, none},
      {"forced: converged at N", {true, false, 5, 30, 5}, conv},
      {"forced: unmet at N is the iteration limit", {false, false, 5, 30, 5}, cap},
      {"forced: stall ignored at N", {true, true, 5, 30, 5}, conv},
      {"forced: unmet and stalled at N", {false, true, 5, 30, 5}, cap},
  };
  // Intermediate protocols consume their per-run allowance, independent of
  // transient convergence or plateau verdicts.
  for (const bool met : {false, true}) {
    for (const bool stalled : {false, true}) {
      for (int iteration = 1; iteration <= 5; ++iteration) {
        ProtocolLevelSample sample{met, stalled, iteration, 5, 0};
        sample.final_protocol = false;
        check(protocol_level_exit(sample) == (iteration < 5 ? none : met ? conv : cap),
              "intermediate protocol consumes exactly its allowance");
      }
    }
  }
  ProtocolLevelSample single{false, true, 1, 1, 0};
  single.final_protocol = false;
  check(protocol_level_exit(single) == cap,
        "one-iteration intermediate allowance ends without false convergence");
  ProtocolLevelSample diagnostic{true, true, 3, 5, 3};
  diagnostic.final_protocol = false;
  check(protocol_level_exit(diagnostic) == conv,
        "explicit diagnostic count overrides intermediate allowance");
  for (const auto& row : exits)
    check(protocol_level_exit(row.sample) == row.expected,
          std::string("protocol_level_exit: ") + row.name);
  // Over every verdict combination: converged exactly when the engine check
  // passes, and a stall never wins over the cap or convergence.
  for (int bits = 0; bits < 8; ++bits) {
    const bool engine = (bits & 1) != 0;
    const bool stalled = (bits & 2) != 0;
    const bool at_cap = (bits & 4) != 0;
    const ProtocolLevelSample sample{engine, stalled, at_cap ? 30 : 3, 30, 0};
    const auto exit = protocol_level_exit(sample);
    check((exit == conv) == engine,
          "protocol_level_exit: converged exactly when the engine check passes");
    check(exit != stall || (!engine && !at_cap && stalled),
          "protocol_level_exit: stalled only below the cap and unconverged");
  }
  check(std::string(to_string(stall)) == "stalled"
            && stop_reason_from_string("iteration_limit") == cap
            && stop_reason_from_string("in_progress") == none
            && stop_reason_from_string("") == none,
        "stop reasons keep their saved spelling");

  std::cout << "convergence settings failures: " << failures << '\n';
  return failures ? 1 : 0;
}
