#pragma once
#include <expected>
#include <span>
#include <stop_token>
#include <string>
#include <vector>

namespace derivean::simulation::initialEquilibrium {
// Row-major upper triangle, N/m. A trial direction has no effect on the accepted loads.
[[nodiscard]] std::expected<std::vector<double>, std::string> directionMeters(std::span<const double> stiffness,
                                                                              std::span<const double> forceNewtons,
                                                                              std::span<const double> shift,
                                                                              std::stop_token cancellation);
} // namespace derivean::simulation::initialEquilibrium
