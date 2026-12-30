#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::gpuFluid {

// Matches Slang GpuFluidMeshletDescriptor (48 bytes = 3 x 16B).
struct alignas(16) GpuFluidMeshletDescriptor {
    glm::vec4 projectedBoundingSphere{0.0f};
    glm::vec4 chartOriginEdgeAndRing{0.0f};
    glm::uvec4 fluidKindAndFlags{0U};
};

static_assert(sizeof(GpuFluidMeshletDescriptor) == 48U && alignof(GpuFluidMeshletDescriptor) == 16U);

} // namespace derivean::render::gpuFluid
