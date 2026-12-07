#pragma once

#include "math/type/Vector3Double.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::engine::voxel {

// Authoritative sphere-anchored local surface modification committed at a specific simulation timeline event.
// Keyed strictly by physical unit direction and physical radius on the planet sphere so revisits from any
// route, anchor orientation, flight detour, or orbital landing preserve the exact physical change (#113).
struct SurfaceLocalModification {
    std::uint64_t modificationIdentifier = 0ULL;
    std::uint64_t appliedEventIndex = 0ULL;
    std::size_t appliedShiftCount = 0U;
    double appliedElapsedTimeSeconds = 0.0;
    std::uint64_t appliedOrbitalMacroEpoch = 0ULL;

    simulation::math::Vector3Double centerUnitDirection{0.0, 0.0, 0.0};
    double radiusMeters = 0.0;

    float bedrockElevationDeltaMeters = 0.0f;
    float fluidDepthDeltaMeters = 0.0f;
    float overrideTemperatureKelvin = -1.0f;
    float overrideGpuMaterialIndex = -1.0f;
    bool smoothCosineFalloff = false;
};

} // namespace derivean::engine::voxel
