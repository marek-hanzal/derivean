#pragma once

#include <cstdint>

namespace derivean::render::gpuMeshlets {

// Matches Slang GpuTerrainMeshletVertex (8 bytes, uint2; 4x smaller than 32 B):
// Karis, Stubbe & Wihlidal (SIGGRAPH 2021, Nanite) cluster-local uint16x3 quantized coordinates paired with
// Cigolle et al. (JCGT 2014) 16-bit snorm8x2 octahedral chart unit normal (docs/credits.md).
struct alignas(8) GpuTerrainMeshletVertex {
    // Low 16 bits = uint16 quantizedEast [0..65535] across [originWestMeters, originWestMeters + horizontalEdgeMeters];
    // High 16 bits = uint16 quantizedSouth [0..65535] across [originNorthMeters, originNorthMeters +
    // horizontalEdgeMeters].
    std::uint32_t packedChartEastAndSouth = 0U;
    // Low 16 bits = uint16 quantizedElevation [0..65535] across [minimumElevationMeters, minimumElevationMeters +
    // elevationSpanMeters]; High 16 bits = 16-bit snorm8x2 octahedral chart unit normal packed via
    // packOctahedralNormalSnorm8x2.
    std::uint32_t packedElevationAndNormal = 0U;
};

static_assert(sizeof(GpuTerrainMeshletVertex) == 8U && alignof(GpuTerrainMeshletVertex) == 8U);

} // namespace derivean::render::gpuMeshlets
