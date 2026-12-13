#pragma once

// The BSH residual of a driven response state, relative to the size of the
// response (step 8.10). The residual scaling study found that residuals of
// states of different kinds (dipole, nuclear displacements of H, C, O, S) are
// comparable only when divided by the size of the response; the largest
// single-function residual judged against T * (1 + largest function norm)
// spread them by a factor of 16 to 43.
#include <madness/chem/MetricHelpers.h>
#include <madness/misc/misc.h>

#include <algorithm>
#include <cmath>
#include <string>
#include <utility>
#include <vector>

namespace molresponse_v3 {

/// What one evaluation of a driven state measured. `value` is what the
/// decision judges with the plain rule (value <= target).
struct RelativeResidual {
  madness::iteration::MetricValue metric;
  double combined_residual = 0.0; // sqrt of the sum of squared function residuals
  double combined_norm = 0.0;     // sqrt of the sum of squared function norms
  bool no_response = false;       // combined norm below the level's threshold
};

/// combined residual / combined norm over every function of the state (x and
/// y parts, both spins where stored). A state whose combined norm is below the
/// level's truncation threshold has no response to divide by: its value is the
/// combined residual itself, and it is marked no_response. The evidence keeps
/// every function's residual and norm (so the largest of each, and the limiting
/// function, can still be read), the combined residual (`current`) and the
/// combined norm (`current_norm`, also the recorded scale).
inline RelativeResidual relative_residual(std::vector<madness::iteration::ComponentEvidence> components,
                                          double threshold) {
  namespace it = madness::iteration;
  RelativeResidual result;
  double residual2 = 0.0, norm2 = 0.0;
  bool norms = true;
  for (const auto& component : components) {
    residual2 += component.residual_norm * component.residual_norm;
    if (component.function_norm) norm2 += *component.function_norm * *component.function_norm;
    else norms = false;
  }
  auto maximum = it::maximum_residual(std::move(components));
  if (maximum.status != it::Availability::measured) {
    result.metric = std::move(maximum);
    return result;
  }
  if (!norms) {
    result.metric = it::MetricValue::invalid("function_norm_unavailable");
    return result;
  }
  result.combined_residual = std::sqrt(residual2);
  result.combined_norm = std::sqrt(norm2);
  result.no_response = !madness::is_finite(result.combined_norm) || result.combined_norm < threshold;
  const double value = result.no_response ? result.combined_residual
                                          : result.combined_residual / result.combined_norm;
  if (!it::finite_nonnegative(value)) {
    result.metric = it::MetricValue::invalid("invalid_relative_residual");
    return result;
  }
  auto metric = it::MetricValue::measured(value, result.combined_norm);
  metric.evidence = std::move(maximum.evidence);
  metric.evidence.current = result.combined_residual;
  metric.evidence.current_norm = result.combined_norm;
  result.metric = std::move(metric);
  return result;
}

/// The largest single-function residual and the largest function norm of a
/// measurement's evidence: the numbers the scaled rule used to judge.
inline std::pair<double, double> largest_residual_and_norm(const madness::iteration::MetricValue& metric) {
  double residual = 0.0, norm = 0.0;
  for (const auto& component : metric.evidence.components) {
    residual = std::max(residual, component.residual_norm);
    if (component.function_norm) norm = std::max(norm, *component.function_norm);
  }
  return {residual, norm};
}

} // namespace molresponse_v3
