// Shared unified 7-ring toroidal 2D ColumnContextClipmap bilinear sampler with 8-cell C^1 cross-ring boundary
// blending shared across Band A Sparse SDF, Band B/C GPU Meshlets, GPU Fluid, and GPU SurfaceLightingClipmap bake.
#pragma once

#include "sparse-sdf/SparseSdfSharedTypes.slang"

struct SparseSdfToroidalCornerQuery {
    uint index00;
    uint index10;
    uint index01;
    uint index11;
    float2 bilinearFraction;
    uint ringIndex;
    float coarseRingBlendWeight;
};

SparseSdfToroidalCornerQuery resolveToroidalClipmapCornersForExactRing(SparseSdfGridUniforms grid, float2 chartXZ,
                                                                       uint ringIndex) {
    const uint ringSide = max(grid.clipmapDimensionsAndCounts.x, 2u);
    const uint ringCount = clamp(grid.clipmapDimensionsAndCounts.y, 1u, sparseSdfClipmapRingCount);
    const uint clampedRingIndex = min(ringIndex, ringCount - 1u);
    const uint ringCellStride = ringSide * ringSide;
    const uint mask = ringSide - 1u;

    const float4 ringInfo = grid.clipmapRingOriginsAndSpacing[clampedRingIndex];
    const float2 local = (chartXZ - ringInfo.xy) / max(ringInfo.z, 0.05);
    const float2 clampedLocal =
        clamp(local, float2(0.0, 0.0), float2(float(ringSide) - 1.001, float(ringSide) - 1.001));
    const uint packedWrap = asuint(ringInfo.w);
    const uint2 wrapOrigin = uint2(packedWrap & 0xFFFFu, (packedWrap >> 16u) & 0xFFFFu);
    const int2 baseCell = int2(floor(clampedLocal));
    const uint2 wrapped00 = (uint2(baseCell) + wrapOrigin) & mask;
    const uint2 wrapped10 = (wrapped00 + uint2(1u, 0u)) & mask;
    const uint2 wrapped01 = (wrapped00 + uint2(0u, 1u)) & mask;
    const uint2 wrapped11 = (wrapped00 + uint2(1u, 1u)) & mask;
    const uint ringBase = clampedRingIndex * ringCellStride;

    SparseSdfToroidalCornerQuery query;
    query.index00 = ringBase + wrapped00.y * ringSide + wrapped00.x;
    query.index10 = ringBase + wrapped10.y * ringSide + wrapped10.x;
    query.index01 = ringBase + wrapped01.y * ringSide + wrapped01.x;
    query.index11 = ringBase + wrapped11.y * ringSide + wrapped11.x;
    query.bilinearFraction = saturate(clampedLocal - float2(baseCell));
    query.ringIndex = clampedRingIndex;
    query.coarseRingBlendWeight = 0.0;
    return query;
}

SparseSdfToroidalCornerQuery resolveToroidalClipmapCornersAtMinimumRing(SparseSdfGridUniforms grid, float2 chartXZ,
                                                                        uint minimumRingIndex) {
    const uint ringSide = max(grid.clipmapDimensionsAndCounts.x, 2u);
    const uint ringCount = clamp(grid.clipmapDimensionsAndCounts.y, 1u, sparseSdfClipmapRingCount);
    const uint activeMinimumValidRing = (grid.clipmapDimensionsAndCounts.w >> 8u) & 0xFu;
    const uint startRing = min(max(minimumRingIndex, activeMinimumValidRing), ringCount - 1u);

    [unroll]
    for (uint ringIndex = 0u; ringIndex < sparseSdfClipmapRingCount; ++ringIndex) {
        if (ringIndex < startRing || ringIndex >= ringCount) {
            continue;
        }
        const float4 ringInfo = grid.clipmapRingOriginsAndSpacing[ringIndex];
        const float2 local = (chartXZ - ringInfo.xy) / max(ringInfo.z, 0.05);
        const bool isLastRing = (ringIndex + 1u == ringCount);
        const float edgeDistanceCells =
            min(min(local.x, local.y), min(float(ringSide) - 1.0 - local.x, float(ringSide) - 1.0 - local.y));
        if (!isLastRing && edgeDistanceCells < 1.5) {
            continue;
        }
        SparseSdfToroidalCornerQuery query = resolveToroidalClipmapCornersForExactRing(grid, chartXZ, ringIndex);
        if (!isLastRing) {
            // Smooth 8-cell cross-ring transition zone eliminates axis-aligned clipmap ring boundaries across all rings.
            query.coarseRingBlendWeight = 1.0 - smoothstep(1.5, 9.5, edgeDistanceCells);
        }
        return query;
    }
    return resolveToroidalClipmapCornersForExactRing(grid, chartXZ, ringCount - 1u);
}

SparseSdfToroidalCornerQuery resolveToroidalClipmapCorners(SparseSdfGridUniforms grid, float2 chartXZ) {
    return resolveToroidalClipmapCornersAtMinimumRing(grid, chartXZ, 0u);
}
