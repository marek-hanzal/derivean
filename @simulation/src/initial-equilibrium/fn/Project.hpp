#pragma once
#include "initial-equilibrium-column/schema/Column.hpp"
#include "initial-equilibrium/schema/Solution.hpp"
#include <expected>
#include <span>
#include <string>

namespace derivean::simulation::initialEquilibrium {
[[nodiscard]] std::expected<Solution, std::string> project(hydrostatic::RadialSolution radial,
                                                           std::span<const Column> columns, unsigned surfaceRefinements,
                                                           double emptyMarginMeters);
} // namespace derivean::simulation::initialEquilibrium
