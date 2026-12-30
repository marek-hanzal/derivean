// Shared unified 7-ring toroidal 2D ColumnContextClipmap bilinear sampler with 8-cell C^1 cross-ring boundary
// blending and centralized buffer load/sample helpers shared across Band A Sparse SDF, Band B/C GPU Meshlets,
// GPU Fluid, 3D Surfels, and GPU SurfaceLightingClipmap bake.
#pragma once

#include "sparse-sdf/SparseSdfSharedTypes.slang"

#ifdef DERIVEAN_DXIL
typedef ByteAddressBuffer ColumnContextClipmapBuffer;
typedef ByteAddressBuffer GeologicalStackRecipeBuffer;
#else
typedef StructuredBuffer<GpuColumnContextCell> ColumnContextClipmapBuffer;
typedef StructuredBuffer<GpuGeologicalStackRecipe> GeologicalStackRecipeBuffer;
#endif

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

    const float4 ringDescriptor = grid.clipmapRingOriginsAndSpacing[clampedRingIndex];
    const float2 local = (chartXZ - ringDescriptor.xy) / max(ringDescriptor.z, 0.05);
    const float2 clampedLocal =
        clamp(local, float2(0.0, 0.0), float2(float(ringSide) - 1.001, float(ringSide) - 1.001));
    const uint packedWrap = asuint(ringDescriptor.w);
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
        const float4 ringDescriptor = grid.clipmapRingOriginsAndSpacing[ringIndex];
        const float2 local = (chartXZ - ringDescriptor.xy) / max(ringDescriptor.z, 0.05);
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

GpuColumnContextCell loadColumnContextCellFromBuffer(ColumnContextClipmapBuffer clipmapBuffer, uint cellIndex) {
#ifdef DERIVEAN_DXIL
    return clipmapBuffer.Load<GpuColumnContextCell>(cellIndex * sparseSdfColumnContextCellByteStride);
#else
    return clipmapBuffer[cellIndex];
#endif
}

GpuGeologicalStackRecipe loadGeologicalStackRecipeFromBuffer(GeologicalStackRecipeBuffer recipeBuffer,
                                                             uint recipeIndex) {
#ifdef DERIVEAN_DXIL
    return recipeBuffer.Load<GpuGeologicalStackRecipe>(recipeIndex * sparseSdfGeologicalStackRecipeByteStride);
#else
    return recipeBuffer[recipeIndex];
#endif
}

float2 loadColumnElevationAndSlopeFromBuffer(ColumnContextClipmapBuffer clipmapBuffer, uint cellIndex) {
#ifdef DERIVEAN_DXIL
    const float4 elevationAndWater = asfloat(clipmapBuffer.Load4(cellIndex * sparseSdfColumnContextCellByteStride));
#else
    const float4 elevationAndWater = clipmapBuffer[cellIndex].elevationAndWater;
#endif
    return float2(elevationAndWater.x, elevationAndWater.w);
}

float2 accumulateWetFluidSupportCorners(GpuColumnContextCell cell00, GpuColumnContextCell cell10,
                                        GpuColumnContextCell cell01, GpuColumnContextCell cell11,
                                        float2 bilinearFraction) {
    const float weight00 = (1.0 - bilinearFraction.x) * (1.0 - bilinearFraction.y) *
                           unpackFluidChannelsUnorm8x4(cell00.packedFluidChannels).w;
    const float weight10 = bilinearFraction.x * (1.0 - bilinearFraction.y) *
                           unpackFluidChannelsUnorm8x4(cell10.packedFluidChannels).w;
    const float weight01 = (1.0 - bilinearFraction.x) * bilinearFraction.y *
                           unpackFluidChannelsUnorm8x4(cell01.packedFluidChannels).w;
    const float weight11 = bilinearFraction.x * bilinearFraction.y *
                           unpackFluidChannelsUnorm8x4(cell11.packedFluidChannels).w;
    const float presenceSum = weight00 + weight10 + weight01 + weight11;
    const float weightedElevationSum = cell00.elevationAndWater.z * weight00 + cell10.elevationAndWater.z * weight10 +
                                       cell01.elevationAndWater.z * weight01 + cell11.elevationAndWater.z * weight11;
    return float2(weightedElevationSum, presenceSum);
}

GpuColumnContextCell sampleColumnContextCellWithFluidSupport(SparseSdfGridUniforms grid,
                                                             ColumnContextClipmapBuffer clipmapBuffer, float2 chartXZ,
                                                             out float fluidSupportElevationMetersOut,
                                                             out float fluidPresenceWeightOut) {
    const SparseSdfToroidalCornerQuery corners = resolveToroidalClipmapCorners(grid, chartXZ);
    const GpuColumnContextCell cell00 = loadColumnContextCellFromBuffer(clipmapBuffer, corners.index00);
    const GpuColumnContextCell cell10 = loadColumnContextCellFromBuffer(clipmapBuffer, corners.index10);
    const GpuColumnContextCell cell01 = loadColumnContextCellFromBuffer(clipmapBuffer, corners.index01);
    const GpuColumnContextCell cell11 = loadColumnContextCellFromBuffer(clipmapBuffer, corners.index11);
    GpuColumnContextCell fineCell = blendColumnContextCells(cell00, cell10, cell01, cell11, corners.bilinearFraction);
    float2 fluidSupportAccumulation =
        accumulateWetFluidSupportCorners(cell00, cell10, cell01, cell11, corners.bilinearFraction);
    if (corners.coarseRingBlendWeight > 1.0e-4) {
        const SparseSdfToroidalCornerQuery coarseCorners =
            resolveToroidalClipmapCornersForExactRing(grid, chartXZ, corners.ringIndex + 1u);
        const GpuColumnContextCell coarseCell00 = loadColumnContextCellFromBuffer(clipmapBuffer, coarseCorners.index00);
        const GpuColumnContextCell coarseCell10 = loadColumnContextCellFromBuffer(clipmapBuffer, coarseCorners.index10);
        const GpuColumnContextCell coarseCell01 = loadColumnContextCellFromBuffer(clipmapBuffer, coarseCorners.index01);
        const GpuColumnContextCell coarseCell11 = loadColumnContextCellFromBuffer(clipmapBuffer, coarseCorners.index11);
        const GpuColumnContextCell coarseCell = blendColumnContextCells(
            coarseCell00, coarseCell10, coarseCell01, coarseCell11, coarseCorners.bilinearFraction);
        const float coarseWeight = saturate(corners.coarseRingBlendWeight);
        fineCell = lerpColumnContextCells(fineCell, coarseCell, coarseWeight);
        const float2 coarseFluidAccumulation = accumulateWetFluidSupportCorners(
            coarseCell00, coarseCell10, coarseCell01, coarseCell11, coarseCorners.bilinearFraction);
        fluidSupportAccumulation = lerp(fluidSupportAccumulation, coarseFluidAccumulation, coarseWeight);
    }
    fluidPresenceWeightOut = fluidSupportAccumulation.y;
    fluidSupportElevationMetersOut =
        fluidSupportAccumulation.y > 1.0e-4 ? (fluidSupportAccumulation.x / fluidSupportAccumulation.y)
                                            : fineCell.elevationAndWater.x;
    return fineCell;
}

GpuColumnContextCell sampleExactRingColumnContextCell(SparseSdfGridUniforms grid,
                                                      ColumnContextClipmapBuffer clipmapBuffer, float2 chartXZ,
                                                      uint ringIndex) {
    const SparseSdfToroidalCornerQuery corners = resolveToroidalClipmapCornersForExactRing(grid, chartXZ, ringIndex);
    const GpuColumnContextCell cell00 = loadColumnContextCellFromBuffer(clipmapBuffer, corners.index00);
    const GpuColumnContextCell cell10 = loadColumnContextCellFromBuffer(clipmapBuffer, corners.index10);
    const GpuColumnContextCell cell01 = loadColumnContextCellFromBuffer(clipmapBuffer, corners.index01);
    const GpuColumnContextCell cell11 = loadColumnContextCellFromBuffer(clipmapBuffer, corners.index11);
    return blendColumnContextCells(cell00, cell10, cell01, cell11, corners.bilinearFraction);
}

GpuColumnContextCell sampleColumnContextCell(SparseSdfGridUniforms grid, ColumnContextClipmapBuffer clipmapBuffer,
                                             float2 chartXZ) {
    float unusedFluidSupportElevationMeters = 0.0;
    float unusedFluidPresenceWeight = 0.0;
    return sampleColumnContextCellWithFluidSupport(grid, clipmapBuffer, chartXZ, unusedFluidSupportElevationMeters,
                                                   unusedFluidPresenceWeight);
}

float2 blendColumnElevationAndSlopeCorners(ColumnContextClipmapBuffer clipmapBuffer,
                                           SparseSdfToroidalCornerQuery corners) {
    const float weight00 = (1.0 - corners.bilinearFraction.x) * (1.0 - corners.bilinearFraction.y);
    const float weight10 = corners.bilinearFraction.x * (1.0 - corners.bilinearFraction.y);
    const float weight01 = (1.0 - corners.bilinearFraction.x) * corners.bilinearFraction.y;
    const float weight11 = corners.bilinearFraction.x * corners.bilinearFraction.y;
    return loadColumnElevationAndSlopeFromBuffer(clipmapBuffer, corners.index00) * weight00 +
           loadColumnElevationAndSlopeFromBuffer(clipmapBuffer, corners.index10) * weight10 +
           loadColumnElevationAndSlopeFromBuffer(clipmapBuffer, corners.index01) * weight01 +
           loadColumnElevationAndSlopeFromBuffer(clipmapBuffer, corners.index11) * weight11;
}

float2 sampleColumnElevationAndSlope(SparseSdfGridUniforms grid, ColumnContextClipmapBuffer clipmapBuffer,
                                     float2 chartXZ) {
    const SparseSdfToroidalCornerQuery corners = resolveToroidalClipmapCorners(grid, chartXZ);
    float2 fineSample = blendColumnElevationAndSlopeCorners(clipmapBuffer, corners);
    if (corners.coarseRingBlendWeight > 1.0e-4) {
        const SparseSdfToroidalCornerQuery coarseCorners =
            resolveToroidalClipmapCornersForExactRing(grid, chartXZ, corners.ringIndex + 1u);
        fineSample = lerp(fineSample, blendColumnElevationAndSlopeCorners(clipmapBuffer, coarseCorners),
                          corners.coarseRingBlendWeight);
    }
    return fineSample;
}

float2 sampleColumnElevationGradientXZ(SparseSdfGridUniforms grid, ColumnContextClipmapBuffer clipmapBuffer,
                                       float2 chartXZ, float centerElevationMeters) {
    const float sampleStepMeters = 0.5;
    const float eastElevationMeters =
        sampleColumnElevationAndSlope(grid, clipmapBuffer, chartXZ + float2(sampleStepMeters, 0.0)).x;
    const float southElevationMeters =
        sampleColumnElevationAndSlope(grid, clipmapBuffer, chartXZ + float2(0.0, sampleStepMeters)).x;
    return float2((eastElevationMeters - centerElevationMeters) * (1.0 / sampleStepMeters),
                  (southElevationMeters - centerElevationMeters) * (1.0 / sampleStepMeters));
}
