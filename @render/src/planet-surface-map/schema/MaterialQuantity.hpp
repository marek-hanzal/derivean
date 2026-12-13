#pragma once

#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"

namespace derivean::render::world {

struct MaterialQuantity {
    engine::camera::OrbitalDiagnosticOverlayMode mode;
    PlanetSurfaceMapLayer PlanetSurfaceMap::* layer;
    bool requiresPressure = false;
};

} // namespace derivean::render::world
