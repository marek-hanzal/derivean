#pragma once

#include <cstdint>

namespace derivean::engine::gpu {

// Static immutable orbital SCVT Voronoi triangle-fan vertex uploaded ONCE to GPU VRAM.
struct GpuPlanetGlobeVertex {
    float directionX = 0.0f;
    float directionY = 0.0f;
    float directionZ = 0.0f;
    float cellCoordinateU = 0.5f;

    float normalX = 0.0f;
    float normalY = 1.0f;
    float normalZ = 0.0f;
    std::uint32_t cellIndex = 0U;
};

} // namespace derivean::engine::gpu
