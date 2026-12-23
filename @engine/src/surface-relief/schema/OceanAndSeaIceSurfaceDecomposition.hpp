#pragma once

#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

// Decomposes an authoritative planetary ocean/coastline surface point into true solid seabed/land elevation,
// local liquid water column depth, dry seabed albedo, and optional floating sea-ice freeboard + optical overlay.
struct OceanAndSeaIceSurfaceDecomposition {
    double solidBedElevationMeters = 0.0;
    double effectiveWaterDepthMeters = 0.0;
    double seaIceFreeboardDeltaMeters = 0.0;
    float seaIceBlendWeight = 0.0f;
    glm::vec3 dryBedAlbedoRgb{0.0f};
    glm::vec3 seaIceSurfaceAlbedoRgb{0.0f};
    bool hasWater = false;
};

} // namespace derivean::engine::surfaceExplorer
