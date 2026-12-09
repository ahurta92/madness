#ifndef MOLRESPONSE_V3_SOLVERS_STUDY_SWITCH_HPP
#define MOLRESPONSE_V3_SOLVERS_STUDY_SWITCH_HPP

// Residual-scaling study only (branch study/residual-scaling, never merged).
// Both switches are environment variables and are off when unset.
//
//   MADQC_STUDY_FIXED_UPDATES="1e-4:20,1e-6:15"
//       At a protocol level whose threshold matches a listed one (relative
//       tolerance 1e-6), every iterated state makes exactly that many updates,
//       whatever its measurements; then the level ends (finish_protocol, or
//       complete at the final level). Invalid states still stop.
//   MADQC_STUDY_DIR=<directory>
//       Driven (FD) states append one JSON line per evaluation to
//       <directory>/<state>.jsonl with extra norms and cheap properties.
//       Recording reads the evaluated functions only; it changes nothing.

#include <cmath>
#include <cstdlib>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>

namespace molresponse_v3::study {

inline std::optional<std::size_t> fixed_updates(double thresh) {
  const char* raw = std::getenv("MADQC_STUDY_FIXED_UPDATES");
  if (!raw || !*raw) return std::nullopt;
  std::stringstream list(raw);
  std::string item;
  while (std::getline(list, item, ',')) {
    const auto colon = item.find(':');
    if (colon == std::string::npos)
      throw std::invalid_argument("MADQC_STUDY_FIXED_UPDATES: expected thresh:count, got " + item);
    const double level = std::stod(item.substr(0, colon));
    const long count = std::stol(item.substr(colon + 1));
    if (!(level > 0.0) || count < 0)
      throw std::invalid_argument("MADQC_STUDY_FIXED_UPDATES: bad entry " + item);
    if (std::abs(level - thresh) <= 1e-6 * thresh) return static_cast<std::size_t>(count);
  }
  return std::nullopt;
}

inline std::string record_dir() {
  const char* raw = std::getenv("MADQC_STUDY_DIR");
  return raw ? std::string(raw) : std::string();
}

} // namespace molresponse_v3::study

#endif // MOLRESPONSE_V3_SOLVERS_STUDY_SWITCH_HPP
