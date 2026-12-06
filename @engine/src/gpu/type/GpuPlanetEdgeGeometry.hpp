#pragma once

#include <cstdint>

namespace derivean::engine::gpu {

// 16-byte aligned GPU storage layout matching Slang compute and vertex shaders.
struct GpuPlanetEdgeGeometry {
    std::uint32_t firstCellIndex = 0U;
    std::uint32_t secondCellIndex = 0U;
    float edgeLengthMeters = 0.0f;
    float centerDistanceMeters = 0.0f;

    float outwardFirstX = 0.0f;
    float outwardFirstY = 0.0f;
    float outwardFirstZ = 0.0f;
    float paddingFirst = 0.0f;

    float outwardSecondX = 0.0f;
    float outwardSecondY = 0.0f;
    float outwardSecondZ = 0.0f;
    float paddingSecond = 0.0f;
};

} // namespace derivean::engine::gpu
