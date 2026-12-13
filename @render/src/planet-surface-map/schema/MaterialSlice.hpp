#pragma once

#include "planet-surface-map/schema/PlanetSurfaceMapLayer.hpp"

namespace derivean::render::world {

// All five diagnostics sample the same point on the same committed depth slice.
struct MaterialSlice {
    PlanetSurfaceMapLayer specificInternalEnergy;
    PlanetSurfaceMapLayer pressure;
    PlanetSurfaceMapLayer pressureAnomaly;
    PlanetSurfaceMapLayer flowSpeed;
    PlanetSurfaceMapLayer density;
};

} // namespace derivean::render::world
