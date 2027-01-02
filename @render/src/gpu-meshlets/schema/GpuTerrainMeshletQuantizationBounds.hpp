#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::gpuMeshlets {

// Matches Slang GpuTerrainMeshletQuantizationBounds (32 bytes, 2 x 16B std140/std430).
// Per-patch/per-meshlet local AABB origin, extents, and virtual skirt drop for 8-byte vertex dequantization
// (Karis, Stubbe & Wihlidal, SIGGRAPH 2021, Nanite; docs/credits.md).
struct alignas(16) GpuTerrainMeshletQuantizationBounds {
    // x = originWestMeters, y = minimumElevationMeters, z = originNorthMeters, w = horizontalEdgeMeters.
    glm::vec4 originAndHorizontalEdgeMeters{0.0f, 0.0f, 0.0f, 1.0f};
    // x = elevationSpanMeters (> 0), y = skirtDropMeters (>= 0), z = patchLevelOrRingIndex, w = reserved.
    glm::vec4 elevationSpanSkirtAndMetadata{1.0f, 0.0f, 0.0f, 0.0f};
};

static_assert(sizeof(GpuTerrainMeshletQuantizationBounds) == 32U &&
              alignof(GpuTerrainMeshletQuantizationBounds) == 16U);

} // namespace derivean::render::gpuMeshlets
