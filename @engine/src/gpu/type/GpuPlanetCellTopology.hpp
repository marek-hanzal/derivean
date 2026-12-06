#pragma once

#include <cstdint>

namespace derivean::engine::gpu {

// 96-byte (6 x float4) GPU storage layout for lock-free per-cell SCVT Voronoi flux summation.
struct GpuPlanetCellTopology {
    float directionX = 0.0f;
    float directionY = 0.0f;
    float directionZ = 0.0f;
    float inverseAreaPerSquareMeter = 0.0f;

    float areaSquareMeters = 0.0f;
    float referenceDepthMeters = 2000.0f;
    float incidentEdgeCount = 6.0f;
    float mantleConvectivePotentialKelvin = 0.0f;

    std::uint32_t incidentEdgeIndex0 = 0U;
    std::uint32_t incidentEdgeIndex1 = 0U;
    std::uint32_t incidentEdgeIndex2 = 0U;
    std::uint32_t incidentEdgeIndex3 = 0U;

    std::uint32_t incidentEdgeIndex4 = 0U;
    std::uint32_t incidentEdgeIndex5 = 0U;
    std::uint32_t polygonVertexCount = 6U;
    std::uint32_t paddingIndices = 0U;

    float incidentEdgeSign0 = 0.0f;
    float incidentEdgeSign1 = 0.0f;
    float incidentEdgeSign2 = 0.0f;
    float incidentEdgeSign3 = 0.0f;

    float incidentEdgeSign4 = 0.0f;
    float incidentEdgeSign5 = 0.0f;
    float paddingSign0 = 0.0f;
    float paddingSign1 = 0.0f;
};

} // namespace derivean::engine::gpu
