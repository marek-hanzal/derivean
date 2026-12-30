#pragma once

#include "gpu-fluid/constant/GpuFluidConstants.hpp"
#include "gpu-meshlets/schema/GpuTerrainMeshletRingConfiguration.hpp"

#include <array>
#include <glm/vec4.hpp>

namespace derivean::render::gpuFluid {

// Matches Slang GpuFluidMeshletBuildUniforms (512 bytes = 32 x 16B std140).
struct alignas(16) GpuFluidMeshletBuildUniforms {
    std::array<gpuMeshlets::GpuTerrainMeshletRingConfiguration, gpuFluidMeshletRingCount> rings{};
    glm::uvec4 dirtyRingMaskAndCounts{0U, gpuFluidMeshletTotalCount, gpuFluidMeshletRingCount, 0U};
    glm::vec4 planetRadiusAndReserved{6'371'000.0f, 0.0f, 0.0f, 0.0f};
};

static_assert(sizeof(GpuFluidMeshletBuildUniforms) == 512U && alignof(GpuFluidMeshletBuildUniforms) == 16U);

} // namespace derivean::render::gpuFluid
