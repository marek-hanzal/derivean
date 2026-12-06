#pragma once

#include <array>

namespace derivean::engine::gpu {

// Compact 3x3 continuous Delaunay-sampled planetary patch covering Domain 3's physical footprint
// ([-16384, 0, +16384] m East x [-16384, 0, +16384] m North around a SurfaceAnchor) so surface
// initialization, travel shifts, and LRU-evicted replays preserve real spatial planetary relief,
// temperature/enthalpy gradients, and volcanic hotspots rather than a flat single-anchor fallback (#107).
struct SurfacePlanetSpatialPatch {
    // Row-major [northIndex * 3 + eastIndex], where index 0 = -16384 m, 1 = 0 m, 2 = +16384 m.
    std::array<double, 9> specificEnthalpyEquivalentKelvin{};
    std::array<double, 9> surfaceElevationOffsetMeters{};
    std::array<double, 9> thermalColumnDepthMeters{};
    bool hasSpatialSamples = false;
};

} // namespace derivean::engine::gpu
