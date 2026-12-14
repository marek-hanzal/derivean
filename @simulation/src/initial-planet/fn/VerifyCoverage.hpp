#pragma once
#include "hydrostatic/schema/RadialSolution.hpp"
#include "initial-planet/schema/Parameters.hpp"
#include <expected>
#include <string>

namespace derivean::simulation::initialPlanet {
// Check a converged S07 candidate prepared with these parameters. Only the selected grid can be published.
[[nodiscard]] std::expected<void, std::string> verifyCoverage(Parameters parameters,
                                                              const hydrostatic::RadialSolution& selected);
} // namespace derivean::simulation::initialPlanet
