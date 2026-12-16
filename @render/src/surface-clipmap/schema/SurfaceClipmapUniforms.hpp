#pragma once

#include "surface-clipmap/constant/SurfaceClipmapSettings.hpp"

#include <array>
#include <glm/vec4.hpp>

namespace derivean::render::world {

// Matches SurfaceClipmapUniforms in SurfaceLightingClipmap.slang.
struct alignas(16) SurfaceClipmapUniforms {
    // Per ring: (minimumValidEastMeters, minimumValidSouthMeters, maximumValidEastMeters, maximumValidSouthMeters).
    std::array<glm::vec4, surfaceClipmapRingCount> ringValidBoundsMeters{};
    // Per ring: (inverseRingExtentPerMeter, texelSpacingMeters, baseElevationMeters, ringActiveFlag).
    std::array<glm::vec4, surfaceClipmapRingCount> ringMetrics{};
};

static_assert(sizeof(SurfaceClipmapUniforms) == 128U);

} // namespace derivean::render::world
