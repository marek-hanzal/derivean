#pragma once

#include "planet-temperature-map/schema/PlanetTemperatureMap.hpp"
#include "post-impact-planet/schema/PostImpactPlanetCooling.hpp"

namespace derivean::render::world {

[[nodiscard]] PlanetTemperatureMap buildPlanetTemperatureMap(const ::derivean::simulation::postImpact::PostImpactPlanetCooling& cooling);

} // namespace derivean::render::world
