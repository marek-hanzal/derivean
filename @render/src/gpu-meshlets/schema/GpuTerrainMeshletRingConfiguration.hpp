#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::gpuMeshlets {

// Matches Slang GpuTerrainMeshletRingConfiguration (32 bytes, 2 x 16B std140).
struct alignas(16) GpuTerrainMeshletRingConfiguration {
    // x = ringOriginWestMeters, y = ringOriginNorthMeters, z = meshletEdgeMeters, w =
    // bit_cast<float>(firstMeshletIndex).
    glm::vec4 originChartEdgeAndFirstMeshlet{0.0f, 0.0f, 16.0f, 0.0f};
    // x = holeMinimumX, y = holeMinimumZ, z = holeMaximumX, w = holeMaximumZ (all zero for Ring 0).
    glm::uvec4 holeBoundsMeshlets{0U, 0U, 0U, 0U};
};

static_assert(sizeof(GpuTerrainMeshletRingConfiguration) == 32U && alignof(GpuTerrainMeshletRingConfiguration) == 16U);

} // namespace derivean::render::gpuMeshlets
