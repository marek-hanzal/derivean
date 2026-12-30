// Shared toroidal 2D ColumnContextClipmap bilinear sampler avoiding code duplication across GPU SDF compute shaders.
#pragma once

#include "sparse-sdf/SparseSdfSharedTypes.slang"

struct SparseSdfToroidalCornerQuery {
    uint index00;
    uint index10;
    uint index01;
    uint index11;
    float2 bilinearFraction;
};

SparseSdfToroidalCornerQuery resolveToroidalClipmapCorners(SparseSdfGridUniforms grid, float2 chartXZ) {
    const uint ring0Side = max(grid.clipmapDimensionsAndCounts.x & 0xFFFFu, 2u);
    const uint ring1Side = max((grid.clipmapDimensionsAndCounts.x >> 16u) & 0xFFFFu, 2u);
    const uint ring0CellCount = ring0Side * ring0Side;
    const uint packedWraps = grid.clipmapDimensionsAndCounts.y;

    const float2 ring0Local =
        (chartXZ - grid.clipmapRing0OriginAndCellSpacing.xy) / max(grid.clipmapRing0OriginAndCellSpacing.z, 0.05);
    if (ring0Local.x >= 1.0 && ring0Local.y >= 1.0 &&
        ring0Local.x < float(ring0Side - 2u) && ring0Local.y < float(ring0Side - 2u)) {
        const uint2 wrapOrigin = uint2(packedWraps & 0xFFu, (packedWraps >> 8u) & 0xFFu);
        const uint mask = ring0Side - 1u;
        const int2 baseCell = int2(floor(ring0Local));
        const uint2 wrapped00 = (uint2(baseCell) + wrapOrigin) & mask;
        const uint2 wrapped10 = (wrapped00 + uint2(1u, 0u)) & mask;
        const uint2 wrapped01 = (wrapped00 + uint2(0u, 1u)) & mask;
        const uint2 wrapped11 = (wrapped00 + uint2(1u, 1u)) & mask;
        SparseSdfToroidalCornerQuery query;
        query.index00 = wrapped00.y * ring0Side + wrapped00.x;
        query.index10 = wrapped10.y * ring0Side + wrapped10.x;
        query.index01 = wrapped01.y * ring0Side + wrapped01.x;
        query.index11 = wrapped11.y * ring0Side + wrapped11.x;
        query.bilinearFraction = saturate(ring0Local - float2(baseCell));
        return query;
    }

    const float2 ring1LocalRaw =
        (chartXZ - grid.clipmapRing1OriginAndCellSpacing.xy) / max(grid.clipmapRing1OriginAndCellSpacing.z, 0.1);
    const float2 ring1Local =
        clamp(ring1LocalRaw, float2(0.0, 0.0), float2(float(ring1Side) - 1.001, float(ring1Side) - 1.001));
    const uint2 wrapOrigin1 = uint2((packedWraps >> 16u) & 0xFFu, (packedWraps >> 24u) & 0xFFu);
    const uint mask1 = ring1Side - 1u;
    const int2 baseCell1 = int2(floor(ring1Local));
    const uint2 wrapped00 = (uint2(baseCell1) + wrapOrigin1) & mask1;
    const uint2 wrapped10 = (wrapped00 + uint2(1u, 0u)) & mask1;
    const uint2 wrapped01 = (wrapped00 + uint2(0u, 1u)) & mask1;
    const uint2 wrapped11 = (wrapped00 + uint2(1u, 1u)) & mask1;
    SparseSdfToroidalCornerQuery query;
    query.index00 = ring0CellCount + wrapped00.y * ring1Side + wrapped00.x;
    query.index10 = ring0CellCount + wrapped10.y * ring1Side + wrapped10.x;
    query.index01 = ring0CellCount + wrapped01.y * ring1Side + wrapped01.x;
    query.index11 = ring0CellCount + wrapped11.y * ring1Side + wrapped11.x;
    query.bilinearFraction = saturate(ring1Local - float2(baseCell1));
    return query;
}
