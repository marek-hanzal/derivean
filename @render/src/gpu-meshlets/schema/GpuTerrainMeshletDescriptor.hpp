#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::gpuMeshlets {

// Matches Slang GpuTerrainMeshletDescriptor (64 bytes, 4 x 16B std140).
struct alignas(16) GpuTerrainMeshletDescriptor {
    // xyz = planet-anchor-projected bounding sphere center [m], w = conservative bounding radius [m].
    glm::vec4 projectedBoundingSphere{0.0f, 0.0f, 0.0f, 0.0f};
    // xyz = average world-curved normal cone axis, w = coneCutoffSinAngle (>= 1.0 disables backface cone cull).
    glm::vec4 backfaceNormalCone{0.0f, 1.0f, 0.0f, 2.0f};
    // x = westMeters, y = northMeters, z = edgeMeters, w = bit_cast<float>(ringIndex).
    glm::vec4 chartOriginEdgeAndRing{0.0f, 0.0f, 16.0f, 0.0f};
    // x = minimumElevationMeters, y = maximumElevationMeters, z = outerRadiusHintMeters, w = bit_cast<float>(flags).
    glm::vec4 elevationBoundsAndFlags{0.0f, 0.0f, 0.0f, 0.0f};
};

static_assert(sizeof(GpuTerrainMeshletDescriptor) == 64U && alignof(GpuTerrainMeshletDescriptor) == 16U);

} // namespace derivean::render::gpuMeshlets
