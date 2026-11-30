#pragma once

// Deck (ResponseParameters) -> ExecutorSettings mapping for the ES iteration
// keys: excited.guess_max_iter, excited.maxsub, excited.kain, excited.maxrotn and
// excited.kain_start_residual (step 6.4). Separate from madqc_adapter.hpp so it can be unit-tested
// without an SCF.

#include "calc/calc_executor.hpp"

#include <madness/chem/ResponseParameters.hpp>

namespace molresponse_v3 {

/// The excited-state solver's own settings; none comes from the frequency
/// response's. The ResponseParameters defaults are the executor's, except
/// guess_max_iter (5 against the executor's warm-up 10), which is retired and
/// applied only if written. excited.maxiter is the excited request's limit
/// (shared_response_input.hpp), not an executor setting.
inline void apply_deck_es_knobs(const ResponseParameters &rp,
                                ExecutorSettings &s) {
  if (rp.is_user_defined("excited.guess_max_iter"))
    s.es_tda_warmup_iters = static_cast<int>(rp.excited_guess_max_iter());
  s.es_kain_maxsub = static_cast<int>(rp.excited_maxsub());
  s.es_kain        = rp.solver_kain("excited");
  s.es_maxrotn     = rp.solver_maxrotn("excited");
  s.es_kain_min_residual = rp.solver_kain_start_residual("excited");
  // D-122: a written value wins over the own-warm-up rule.
  s.es_kain_min_residual_written = rp.is_user_defined("excited.kain_start_residual");
}

} // namespace molresponse_v3
