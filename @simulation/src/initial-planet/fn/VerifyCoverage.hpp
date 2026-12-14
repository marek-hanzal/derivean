#pragma once
#include "hydrostatic/schema/RadialSolution.hpp"
#include "initial-planet/schema/Parameters.hpp"
#include <expected>
#include <string>

namespace derivean::simulation::initialPlanet {
// Compare successive S06 midpoint solves for the S07 parameters before constructing any occupied points.
[[nodiscard]] std::expected<void, std::string> verifyCoverage(Parameters parameters,
                                                              const hydrostatic::RadialSolution& selected);
} // namespace derivean::simulation::initialPlanet
