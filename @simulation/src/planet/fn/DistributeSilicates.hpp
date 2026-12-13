#pragma once
#include "impact/schema/HeatingMoments.hpp"
#include "planet/fn/SettleSilicates.hpp"
#include <span>

namespace derivean::simulation::planet {
[[nodiscard]] Settlement distributeSilicates(PlanetInterior& solution, std::span<const impact::HeatingMoments> polygons,
                                             std::span<const double> sphereFractions,
                                             const atmosphere::InitialAtmosphere& inherited,
                                             std::span<const double> areas, double heatingScale, double& totalMass,
                                             double& heatingWeight, double& densityChange);
} // namespace derivean::simulation::planet
