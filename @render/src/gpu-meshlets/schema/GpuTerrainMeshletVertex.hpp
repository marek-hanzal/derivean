#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::gpuMeshlets {

// Matches Slang GpuTerrainMeshletVertex (32 bytes, 2 x 16B std140; -33.3% VRAM/bandwidth vs 48B) with Cigolle et al.
// (2014) snorm16x2 octahedral normal and Strugar (2009) CDLOD geomorphing payload.
struct alignas(16) GpuTerrainMeshletVertex {
    // x = chartEastMeters, y = elevationMeters, z = chartSouthMeters, w = skirtDropMeters (0 on surface).
    glm::vec4 chartPositionAndSkirt{0.0f, 0.0f, 0.0f, 0.0f};
    // x = snorm16x2 octahedral chartUnitNormal, y = bit_cast<uint32>(coarseElevationDeltaMeters),
    // z = binary16(slopeGradient) | (unorm16(morphStartRatio) << 16), w = ringIndexOrPatchLevel.
    glm::uvec4 packedNormalAndMorph{0U, 0U, 0U, 0U};
};

static_assert(sizeof(GpuTerrainMeshletVertex) == 32U && alignof(GpuTerrainMeshletVertex) == 16U);

} // namespace derivean::render::gpuMeshlets
