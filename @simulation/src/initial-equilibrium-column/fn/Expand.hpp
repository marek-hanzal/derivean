#pragma once
#include "hydrostatic/schema/RadialSolution.hpp"
#include "initial-equilibrium-column/schema/Column.hpp"
#include <expected>
#include <span>
#include <string>

namespace derivean::simulation::initialEquilibrium {
[[nodiscard]] std::expected<void, std::string> expand(hydrostatic::RadialSolution& radial, std::span<Column> columns,
                                                      double specificEntropyJoulesPerKilogramKelvin);
[[nodiscard]] std::expected<void, std::string> checkProfile(hydrostatic::RadialSolution& radial,
                                                            std::span<const Column> columns,
                                                            double specificEntropyJoulesPerKilogramKelvin);
} // namespace derivean::simulation::initialEquilibrium
