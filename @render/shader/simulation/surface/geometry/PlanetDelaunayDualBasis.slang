#pragma once

#include "simulation/math/DoubleSingleGeometry.slang"

struct GpuPlanetDelaunayTriangleTopology {
    float4 dualBasisHigh[3];
    float4 dualBasisLow[3];
    uint4 cellIndices;
};

// The homogeneous weights retain the signed edge tests for triangle selection.
float2 planetDelaunayHomogeneousWeight(
    GpuPlanetDelaunayTriangleTopology triangle, uint corner, DoubleSingleGeometryVector earthFixedDirection
) {
    const DoubleSingleGeometryVector row = {triangle.dualBasisHigh[corner].xyz, triangle.dualBasisLow[corner].xyz};
    return dotDoubleSingleGeometryVectors(row, earthFixedDirection);
}

// Call on the containing triangle. Keep the two words through elevation reconstruction.
DoubleSingleGeometryVector planetDelaunayBarycentricWeights(
    GpuPlanetDelaunayTriangleTopology triangle, DoubleSingleGeometryVector earthFixedDirection
) {
    const float2 first = planetDelaunayHomogeneousWeight(triangle, 0, earthFixedDirection);
    const float2 second = planetDelaunayHomogeneousWeight(triangle, 1, earthFixedDirection);
    const float2 third = planetDelaunayHomogeneousWeight(triangle, 2, earthFixedDirection);
    const float2 total = addDoubleSingleGeometry(addDoubleSingleGeometry(first, second), third);
    return makeDoubleSingleGeometryVector(divideDoubleSingleGeometry(first, total),
        divideDoubleSingleGeometry(second, total), divideDoubleSingleGeometry(third, total));
}
