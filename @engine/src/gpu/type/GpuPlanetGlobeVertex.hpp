#pragma once

#include <cstdint>

namespace derivean::engine::gpu {

// Immutable Delaunay render vertex. Flat map coordinates can vary per triangle at the seam.
struct GpuPlanetGlobeVertex {
    float directionX = 0.0f;
    float directionY = 0.0f;
    float directionZ = 0.0f;
    float flatMapLongitudeRadians = 0.0f;

    float flatMapLatitudeRadians = 0.0f;
    std::uint32_t sourceTriangleFirstVertex = 0U;
    std::uint32_t sourceTriangleCorner = 0U;
    std::uint32_t cellIndex = 0U;
};

static_assert(sizeof(GpuPlanetGlobeVertex) == 32U);

} // namespace derivean::engine::gpu
