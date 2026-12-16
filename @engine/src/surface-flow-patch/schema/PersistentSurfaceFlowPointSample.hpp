#pragma once

#include "surface-flow-patch/schema/WorldSurfaceFlowTileKey.hpp"

#include <glm/vec2.hpp>

namespace derivean::engine::surfaceFlowPatch {

// Authoritative point reading from the unique canonical owning tile covering a world surface direction.
struct PersistentSurfaceFlowPointSample {
    bool valid = false;
    WorldSurfaceFlowTileKey ownerTileKey{};
    double surfaceElevationMeters = 0.0;
    double mobileDepthMeters = 0.0;
    double temperatureKelvin = 0.0;
    double skinTemperatureKelvin = 0.0;
    glm::dvec2 unitDischargeEastSouthSquareMetersPerSecond{0.0, 0.0};
};

} // namespace derivean::engine::surfaceFlowPatch
