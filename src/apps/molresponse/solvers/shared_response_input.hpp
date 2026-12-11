#pragma once
#include <madness/chem/ResponseParameters.hpp>

namespace molresponse_v3 {
/// The two response solvers' requests (step 6.4). They share the written
/// convergence targets, the floor and the checkpoint cadence, each of which a
/// solver may override (`freq.convergence.*`, `excited.convergence.*`), and
/// each has its own iteration limit (`freq.maxiter`, `excited.maxiter`).
struct SharedRequests {
  madness::iteration::Request driven;   // the frequency response
  madness::iteration::Request excited;  // the excited states
  // The driven states' iteration limit at a level that is not the final one
  // (freq.intermediate_maxiter, step 8.10); `driven.max_updates` is the final
  // level's (freq.maxiter).
  std::size_t driven_intermediate_max_updates = 15;
};

inline std::optional<SharedRequests>
shared_response_request(const ResponseParameters &parameters) {
  namespace it = madness::iteration;
  const auto written = parameters.to_json_if_precedence("defined");
  for (const auto &[key, value] : written.items()) {
    (void)value;
    if (key == "dconv" || key == "convergence.use_default_criteria" ||
        key.starts_with("stall."))
      throw std::invalid_argument("unknown input for shared response: " + key);
    if (const auto retired = it::retired_convergence_input(key))
      throw std::invalid_argument(*retired);
  }
  // Only written targets enter the request. Each solver's model supplies its
  // default criteria and targets; a target it cannot judge is reported.
  it::Request request;
  for (auto metric : {it::Metric::bsh_residual, it::Metric::density_change,
                      it::Metric::energy_change, it::Metric::kinetic_change}) {
    const auto key = std::string("convergence.") + it::metric_name(metric);
    if (!parameters.is_user_defined(key))
      continue;
    const double target = parameters.get<double>(key);
    if (!it::finite_nonnegative(target))
      throw std::invalid_argument("invalid convergence target: " + key);
    request.targets[metric] = target;
  }
  if (parameters.is_user_defined("convergence.floor_factor")) {
    request.floor_factor = parameters.get<double>("convergence.floor_factor");
    if (!it::finite_nonnegative(*request.floor_factor))
      throw std::invalid_argument(
          "convergence.floor_factor must be finite and not negative");
  }
  const int interval = parameters.get<int>("checkpoint.every_iterations");
  if (interval < 0)
    throw std::invalid_argument("negative checkpoint cadence");
  request.checkpoint_interval = static_cast<std::size_t>(interval);
  SharedRequests requests{request, request};
  const auto apply_overrides = [&](const std::string &solver, it::Request &own) {
    for (const auto &key : ResponseParameters::override_keys(solver)) {
      if (!parameters.is_user_defined(key))
        continue;
      const auto value = parameters.get<double>(key);
      if (!it::finite_nonnegative(value))
        throw std::invalid_argument("invalid convergence target: " + key);
      const auto name = key.substr(key.rfind('.') + 1);
      if (name == "floor_factor") {
        own.floor_factor = value;
        continue;
      }
      for (auto metric : {it::Metric::bsh_residual, it::Metric::density_change,
                          it::Metric::energy_change, it::Metric::kinetic_change})
        if (name == it::metric_name(metric))
          own.targets[metric] = value;
    }
  };
  apply_overrides("freq", requests.driven);
  apply_overrides("excited", requests.excited);
  requests.driven.max_updates = parameters.solver_maxiter("freq");
  requests.driven_intermediate_max_updates = parameters.get<size_t>("freq.intermediate_maxiter");
  requests.excited.max_updates = parameters.solver_maxiter("excited");
  return requests;
}
} // namespace molresponse_v3
