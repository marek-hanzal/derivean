#pragma once

#include "planet-surface-map/schema/PlanetSurfaceMapLayer.hpp"

namespace derivean::render::world {

// The advected fraction describes the whole material cell containing the sampled point.
struct MaterialSlice {
    PlanetSurfaceMapLayer specificInternalEnergy;
    PlanetSurfaceMapLayer pressure;
    PlanetSurfaceMapLayer pressureAnomaly;
    PlanetSurfaceMapLayer flowSpeed;
    PlanetSurfaceMapLayer density;
    PlanetSurfaceMapLayer advectedMass;
};

} // namespace derivean::render::world
