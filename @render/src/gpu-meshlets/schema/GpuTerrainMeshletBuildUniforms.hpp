#pragma once

#include "gpu-meshlets/constant/GpuTerrainMeshletConstants.hpp"
#include "gpu-meshlets/schema/GpuTerrainMeshletRingConfiguration.hpp"

#include <array>
#include <glm/vec4.hpp>

namespace derivean::render::gpuMeshlets {

// Matches Slang GpuTerrainMeshletBuildUniforms (448 bytes, 28 x 16B std140).
struct alignas(16) GpuTerrainMeshletBuildUniforms {
    std::array<GpuTerrainMeshletRingConfiguration, gpuTerrainMeshletRingCount> rings{};
    // x = dirtyRingBitmask, y = totalMeshletCount, z = ringCount, w = reservedFlags.
    glm::uvec4 dirtyRingMaskAndCounts{0U, gpuTerrainMeshletTotalCount, gpuTerrainMeshletRingCount, 0U};
    // x = planetRadiusMeters, y = reserved, z = reserved, w = reserved.
    glm::vec4 planetRadiusAndReserved{6'371'000.0f, 0.0f, 0.0f, 0.0f};
};

static_assert(sizeof(GpuTerrainMeshletBuildUniforms) == 448U && alignof(GpuTerrainMeshletBuildUniforms) == 16U);

} // namespace derivean::render::gpuMeshlets
