#pragma once
#include "hydrostatic/schema/RadialInput.hpp"
#include "hydrostatic/schema/RadialSolution.hpp"
#include "initial-planet/schema/Parameters.hpp"
#include <expected>
#include <string>

namespace derivean::simulation::initialPlanet {
// Compare successive S06 midpoint solves for the S07 parameters before constructing any occupied points.
[[nodiscard]] std::expected<void, std::string> verifyCoverage(Parameters parameters,
                                                              const hydrostatic::RadialSolution& selected);

// Check the distinct spherical S07 prescription that accompanies the final occupied fields.
[[nodiscard]] std::expected<void, std::string> verifyProfileCoverage(const hydrostatic::RadialInput& input,
                                                                     const hydrostatic::RadialSolution& profile);
} // namespace derivean::simulation::initialPlanet
