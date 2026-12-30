#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::gpuFluid {

// Matches Slang GpuFluidMeshletVertex (48 bytes = 3 x 16B std140): full-precision chart position + depth, octahedral
// snorm16x2 chart normal, binary16 thermal/wave/absorption channels, and unorm8x4 melt/ice/presence/crust state.
struct alignas(16) GpuFluidMeshletVertex {
    glm::vec4 chartPositionAndDepthMeters{0.0f};
    glm::uvec4 packedNormalThermalAndState{0U};
    glm::uvec4 packedOpticsAndWaveDirection{0U};
};

static_assert(sizeof(GpuFluidMeshletVertex) == 48U && alignof(GpuFluidMeshletVertex) == 16U);

} // namespace derivean::render::gpuFluid
