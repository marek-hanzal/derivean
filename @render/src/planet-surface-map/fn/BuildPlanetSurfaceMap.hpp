#pragma once

#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "post-impact-planet/schema/PostImpactPlanetCooling.hpp"

namespace derivean::render::world {

[[nodiscard]] PlanetSurfaceMap buildPlanetSurfaceMap(const ::derivean::simulation::postImpact::PostImpactPlanetCooling& cooling);

} // namespace derivean::render::world
