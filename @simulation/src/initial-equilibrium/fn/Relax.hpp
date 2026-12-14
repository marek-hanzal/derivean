#pragma once
#include "initial-equilibrium/schema/Solution.hpp"
#include <expected>
#include <stop_token>
#include <string>

namespace derivean::simulation::initialEquilibrium {
[[nodiscard]] std::expected<void, std::string> relax(Solution& solution, double specificEntropyJoulesPerKilogramKelvin,
                                                     double emptyMarginMeters, double relativeTolerance,
                                                     std::stop_token cancellation);
} // namespace derivean::simulation::initialEquilibrium
