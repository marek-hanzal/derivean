#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::gpuMeshlets {

// Matches Slang GpuTerrainMeshletDescriptor (48 bytes, 3 x 16B std140; -25% bandwidth vs 64B) with Cigolle et al.
// (2014) snorm16x2 octahedral backface normal-cone axis.
struct alignas(16) GpuTerrainMeshletDescriptor {
    // xyz = planet-anchor-projected bounding sphere center [m], w = conservative bounding radius [m].
    glm::vec4 projectedBoundingSphere{0.0f, 0.0f, 0.0f, 0.0f};
    // x = westMeters, y = northMeters, z = edgeMeters, w = bit_cast<float>(ringIndex).
    glm::vec4 chartOriginEdgeAndRing{0.0f, 0.0f, 16.0f, 0.0f};
    // x = snorm16x2 octahedral backface cone axis, y = bit_cast<uint32>(coneCutoffSinAngle),
    // z = binary16x2(minimumElevationMeters, maximumElevationMeters), w = descriptorFlags.
    glm::uvec4 packedConeElevationAndFlags{0U, 0x40000000U, 0U, 0U};
};

static_assert(sizeof(GpuTerrainMeshletDescriptor) == 48U && alignof(GpuTerrainMeshletDescriptor) == 16U);

} // namespace derivean::render::gpuMeshlets
