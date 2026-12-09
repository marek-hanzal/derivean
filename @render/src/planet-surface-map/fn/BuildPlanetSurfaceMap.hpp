#pragma once

#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "post-impact-planet/schema/PostImpactPlanetCooling.hpp"
#include "regional-surface-relief/schema/RegionalSurfaceRelief.hpp"

namespace derivean::render::world {

[[nodiscard]] PlanetSurfaceMap buildPlanetSurfaceMap(const ::derivean::simulation::postImpact::PostImpactPlanetCooling& cooling,
    const engine::surfaceExplorer::RegionalSurfaceRelief& relief);

} // namespace derivean::render::world
