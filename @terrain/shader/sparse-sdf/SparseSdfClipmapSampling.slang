// Cohesive unified 9-ring toroidal 2D ColumnContextClipmap bilinear sampler (488 lines) with 8-cell C^1 cross-ring
// boundary blending, slim field-by-field loads, shared Band A<->B macro-normal/curvature sampling, and terrace step
// profile lookup shared across Band A/B/C, collision bubble, fluid, and surfels.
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
    int2 baseCell;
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
    query.baseCell = baseCell;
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

uint loadColumnPackedMetadataFromBuffer(ColumnContextClipmapBuffer clipmapBuffer, uint cellIndex) {
#ifdef DERIVEAN_DXIL
    return clipmapBuffer.Load(cellIndex * sparseSdfColumnContextCellByteStride + 164u);
#else
    return clipmapBuffer[cellIndex].packedMetadata;
#endif
}

float loadColumnAppliedMesoDeltaMetersFromBuffer(ColumnContextClipmapBuffer clipmapBuffer, uint cellIndex) {
#ifdef DERIVEAN_DXIL
    return asfloat(clipmapBuffer.Load(cellIndex * sparseSdfColumnContextCellByteStride + 176u));
#else
    return clipmapBuffer[cellIndex].mesoElevationAndReserved.x;
#endif
}

// Returns 0 = none, 1 = columnar cooling prisms, 2 = close-range gentle-terrain embedded megablocks (slope-culled!).
uint loadRecipeSharpFeatureKindForSlope(GeologicalStackRecipeBuffer recipeBuffer, uint recipeIndex,
                                        float slopeGradient) {
#ifdef DERIVEAN_DXIL
    const uint baseOffset = recipeIndex * sparseSdfGeologicalStackRecipeByteStride;
    const float4 pass4ColumnarCooling = asfloat(recipeBuffer.Load4(baseOffset + 208u));
    const float4 pass4FacetedAndMegablocks = asfloat(recipeBuffer.Load4(baseOffset + 224u));
#else
    const float4 pass4ColumnarCooling = recipeBuffer[recipeIndex].pass4ColumnarCooling;
    const float4 pass4FacetedAndMegablocks = recipeBuffer[recipeIndex].pass4FacetedAndMegablocks;
#endif
    if (pass4ColumnarCooling.x > 0.15) {
        return slopeGradient > 0.03 ? 1u : 0u;
    }
    const bool hasMegablocks = pass4FacetedAndMegablocks.z > 0.05;
    if (hasMegablocks && slopeGradient < 1.35) {
        return 2u;
    }
    return 0u;
}

uint sampleNearestColumnMetadataAndSlopeCloseRange(SparseSdfGridUniforms grid, ColumnContextClipmapBuffer clipmapBuffer,
                                                   float2 chartXZ, out float slopeGradientOut) {
    uint nearestCellIndex = 0u;
    const uint ringSide = max(grid.clipmapDimensionsAndCounts.x, 2u);
    const uint activeMinimumValidRing = (grid.clipmapDimensionsAndCounts.w >> 8u) & 0xFu;
    bool resolvedRingZero = false;
    if (activeMinimumValidRing == 0u) {
        const float4 ringDescriptor = grid.clipmapRingOriginsAndSpacing[0];
        const float2 local = (chartXZ - ringDescriptor.xy) / max(ringDescriptor.z, 0.05);
        if (local.x >= 0.0 && local.y >= 0.0 && local.x < float(ringSide - 1u) && local.y < float(ringSide - 1u)) {
            const uint mask = ringSide - 1u;
            const uint packedWrap = asuint(ringDescriptor.w);
            const uint2 wrapOrigin = uint2(packedWrap & 0xFFFFu, (packedWrap >> 16u) & 0xFFFFu);
            const uint2 wrapped = (uint2(int2(floor(local + float2(0.5, 0.5)))) + wrapOrigin) & mask;
            nearestCellIndex = wrapped.y * ringSide + wrapped.x;
            resolvedRingZero = true;
        }
    }
    if (!resolvedRingZero) {
        SparseSdfToroidalCornerQuery corners = resolveToroidalClipmapCorners(grid, chartXZ);
        if (corners.coarseRingBlendWeight >= 0.5) {
            corners = resolveToroidalClipmapCornersForExactRing(grid, chartXZ, corners.ringIndex + 1u);
        }
        const bool eastHalf = corners.bilinearFraction.x >= 0.5;
        const bool southHalf = corners.bilinearFraction.y >= 0.5;
        nearestCellIndex =
            southHalf ? (eastHalf ? corners.index11 : corners.index01) : (eastHalf ? corners.index10 : corners.index00);
    }
    slopeGradientOut = max(loadColumnElevationAndSlopeFromBuffer(clipmapBuffer, nearestCellIndex).y, 0.0);
    return loadColumnPackedMetadataFromBuffer(clipmapBuffer, nearestCellIndex);
}

float4 loadColumnFloat4Field(ColumnContextClipmapBuffer clipmapBuffer, uint cellIndex, uint byteOffset) {
#ifdef DERIVEAN_DXIL
    return asfloat(clipmapBuffer.Load4(cellIndex * sparseSdfColumnContextCellByteStride + byteOffset));
#else
    if (byteOffset == 0u) {
        return clipmapBuffer[cellIndex].elevationAndWater;
    }
    if (byteOffset == 16u) {
        return clipmapBuffer[cellIndex].axesChartVectors;
    }
    if (byteOffset == 32u) {
        return clipmapBuffer[cellIndex].tectonicAndClimate;
    }
    if (byteOffset == 48u) {
        return clipmapBuffer[cellIndex].surficialThicknesses;
    }
    if (byteOffset == 64u) {
        return clipmapBuffer[cellIndex].macroCoupling;
    }
    if (byteOffset == 80u) {
        return clipmapBuffer[cellIndex].gatesAndExposure;
    }
    if (byteOffset == 96u) {
        return clipmapBuffer[cellIndex].fallbackOptics;
    }
    return float4(clipmapBuffer[cellIndex].fluidWetness, clipmapBuffer[cellIndex].waterDepthMeters,
                  clipmapBuffer[cellIndex].strataPhasePrimary, clipmapBuffer[cellIndex].fluidTemperatureKelvin);
#endif
}

float4 blendColumnFloat4Field(ColumnContextClipmapBuffer clipmapBuffer, SparseSdfToroidalCornerQuery corners,
                              uint byteOffset) {
    const float weight00 = (1.0 - corners.bilinearFraction.x) * (1.0 - corners.bilinearFraction.y);
    const float weight10 = corners.bilinearFraction.x * (1.0 - corners.bilinearFraction.y);
    const float weight01 = (1.0 - corners.bilinearFraction.x) * corners.bilinearFraction.y;
    const float weight11 = corners.bilinearFraction.x * corners.bilinearFraction.y;
    return loadColumnFloat4Field(clipmapBuffer, corners.index00, byteOffset) * weight00 +
           loadColumnFloat4Field(clipmapBuffer, corners.index10, byteOffset) * weight10 +
           loadColumnFloat4Field(clipmapBuffer, corners.index01, byteOffset) * weight01 +
           loadColumnFloat4Field(clipmapBuffer, corners.index11, byteOffset) * weight11;
}

// Slim field-by-field terrain-only clipmap sampler for Pass 1c sharp refiners (~16 peak registers vs 176!) that
// skips unused fluid fields and computes analytical bilinear terrainGradientXZ with zero extra loads.
GpuColumnContextCell sampleSlimColumnGeometryContextAndGradient(SparseSdfGridUniforms grid,
                                                                ColumnContextClipmapBuffer clipmapBuffer,
                                                                float2 chartXZ, out float2 terrainGradientXZOut) {
    const SparseSdfToroidalCornerQuery corners = resolveToroidalClipmapCorners(grid, chartXZ);
    const float4 elevationCorner00 = loadColumnFloat4Field(clipmapBuffer, corners.index00, 0u);
    const float4 elevationCorner10 = loadColumnFloat4Field(clipmapBuffer, corners.index10, 0u);
    const float4 elevationCorner01 = loadColumnFloat4Field(clipmapBuffer, corners.index01, 0u);
    const float4 elevationCorner11 = loadColumnFloat4Field(clipmapBuffer, corners.index11, 0u);
    const float fractionX = corners.bilinearFraction.x;
    const float fractionY = corners.bilinearFraction.y;
    const float weight00 = (1.0 - fractionX) * (1.0 - fractionY);
    const float weight10 = fractionX * (1.0 - fractionY);
    const float weight01 = (1.0 - fractionX) * fractionY;
    const float weight11 = fractionX * fractionY;
    const float inverseSpacing = 1.0 / max(grid.clipmapRingOriginsAndSpacing[corners.ringIndex].z, 0.05);
    terrainGradientXZOut =
        float2(lerp(elevationCorner10.x - elevationCorner00.x, elevationCorner11.x - elevationCorner01.x, fractionY) *
                   inverseSpacing,
               lerp(elevationCorner01.x - elevationCorner00.x, elevationCorner11.x - elevationCorner10.x, fractionX) *
                   inverseSpacing);

    GpuColumnContextCell cell = (GpuColumnContextCell)0;
    cell.elevationAndWater = elevationCorner00 * weight00 + elevationCorner10 * weight10 +
                             elevationCorner01 * weight01 + elevationCorner11 * weight11;
    cell.axesChartVectors = blendColumnFloat4Field(clipmapBuffer, corners, 16u);
    cell.tectonicAndClimate = blendColumnFloat4Field(clipmapBuffer, corners, 32u);
    cell.surficialThicknesses = blendColumnFloat4Field(clipmapBuffer, corners, 48u);
    cell.macroCoupling = blendColumnFloat4Field(clipmapBuffer, corners, 64u);
    cell.gatesAndExposure = blendColumnFloat4Field(clipmapBuffer, corners, 80u);
    const float4 fluidAuxiliary = blendColumnFloat4Field(clipmapBuffer, corners, 144u);
    cell.fluidWetness = fluidAuxiliary.x;
    cell.strataPhasePrimary = fluidAuxiliary.z;
    const uint nearestIndex =
        (fractionY >= 0.5) ? ((fractionX >= 0.5) ? corners.index11 : corners.index01)
                           : ((fractionX >= 0.5) ? corners.index10 : corners.index00);
    cell.packedMetadata = loadColumnPackedMetadataFromBuffer(clipmapBuffer, nearestIndex);

    if (corners.coarseRingBlendWeight > 1.0e-4) {
        const SparseSdfToroidalCornerQuery coarse =
            resolveToroidalClipmapCornersForExactRing(grid, chartXZ, corners.ringIndex + 1u);
        const float coarseWeight = saturate(corners.coarseRingBlendWeight);
        const float4 coarseElevationCorner00 = loadColumnFloat4Field(clipmapBuffer, coarse.index00, 0u);
        const float4 coarseElevationCorner10 = loadColumnFloat4Field(clipmapBuffer, coarse.index10, 0u);
        const float4 coarseElevationCorner01 = loadColumnFloat4Field(clipmapBuffer, coarse.index01, 0u);
        const float4 coarseElevationCorner11 = loadColumnFloat4Field(clipmapBuffer, coarse.index11, 0u);
        const float coarseFractionX = coarse.bilinearFraction.x;
        const float coarseFractionY = coarse.bilinearFraction.y;
        const float coarseInverseSpacing = 1.0 / max(grid.clipmapRingOriginsAndSpacing[coarse.ringIndex].z, 0.05);
        const float2 coarseGradient =
            float2(lerp(coarseElevationCorner10.x - coarseElevationCorner00.x,
                        coarseElevationCorner11.x - coarseElevationCorner01.x, coarseFractionY) *
                       coarseInverseSpacing,
                   lerp(coarseElevationCorner01.x - coarseElevationCorner00.x,
                        coarseElevationCorner11.x - coarseElevationCorner10.x, coarseFractionX) *
                       coarseInverseSpacing);
        terrainGradientXZOut = lerp(terrainGradientXZOut, coarseGradient, coarseWeight);
        const float4 coarseElevationAndWater =
            coarseElevationCorner00 * ((1.0 - coarseFractionX) * (1.0 - coarseFractionY)) +
            coarseElevationCorner10 * (coarseFractionX * (1.0 - coarseFractionY)) +
            coarseElevationCorner01 * ((1.0 - coarseFractionX) * coarseFractionY) +
            coarseElevationCorner11 * (coarseFractionX * coarseFractionY);
        cell.elevationAndWater = lerp(cell.elevationAndWater, coarseElevationAndWater, coarseWeight);
        cell.axesChartVectors =
            lerp(cell.axesChartVectors, blendColumnFloat4Field(clipmapBuffer, coarse, 16u), coarseWeight);
        cell.tectonicAndClimate =
            lerp(cell.tectonicAndClimate, blendColumnFloat4Field(clipmapBuffer, coarse, 32u), coarseWeight);
        cell.surficialThicknesses =
            lerp(cell.surficialThicknesses, blendColumnFloat4Field(clipmapBuffer, coarse, 48u), coarseWeight);
        cell.macroCoupling =
            lerp(cell.macroCoupling, blendColumnFloat4Field(clipmapBuffer, coarse, 64u), coarseWeight);
        cell.gatesAndExposure =
            lerp(cell.gatesAndExposure, blendColumnFloat4Field(clipmapBuffer, coarse, 80u), coarseWeight);
        const float4 coarseFluidAuxiliary = blendColumnFloat4Field(clipmapBuffer, coarse, 144u);
        cell.fluidWetness = lerp(cell.fluidWetness, coarseFluidAuxiliary.x, coarseWeight);
        cell.strataPhasePrimary = lerp(cell.strataPhasePrimary, coarseFluidAuxiliary.z, coarseWeight);
        if (coarseWeight >= 0.5) {
            const uint coarseNearest =
                (coarseFractionY >= 0.5) ? ((coarseFractionX >= 0.5) ? coarse.index11 : coarse.index01)
                                         : ((coarseFractionX >= 0.5) ? coarse.index10 : coarse.index00);
            cell.packedMetadata = loadColumnPackedMetadataFromBuffer(clipmapBuffer, coarseNearest);
        }
    }
    return cell;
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

// Computes a ring-aware C^1 central-difference step spanning adjacent clipmap cell centers so Band A and Band B/C
// agree bit-for-bit across the 135 m seam and avoid piecewise-constant bilinear-cell normal faceting at all ranges.
float computeSharedMacroTerrainNormalStepMeters(SparseSdfGridUniforms grid, float2 chartXZ,
                                                float pixelConeRadiusMeters) {
    const SparseSdfToroidalCornerQuery corners = resolveToroidalClipmapCorners(grid, chartXZ);
    const float fineSpacingMeters = max(grid.clipmapRingOriginsAndSpacing[corners.ringIndex].z, 0.5);
    float effectiveSpacingMeters = fineSpacingMeters;
    if (corners.coarseRingBlendWeight > 1.0e-4) {
        const uint ringCount = clamp(grid.clipmapDimensionsAndCounts.y, 1u, sparseSdfClipmapRingCount);
        const uint coarseRingIndex = min(corners.ringIndex + 1u, ringCount - 1u);
        const float coarseSpacingMeters = max(grid.clipmapRingOriginsAndSpacing[coarseRingIndex].z, 0.5);
        effectiveSpacingMeters = lerp(fineSpacingMeters, coarseSpacingMeters, corners.coarseRingBlendWeight);
    }
    return clamp(max(2.0, max(effectiveSpacingMeters * 0.72, pixelConeRadiusMeters * 2.4)), 2.0, 16384.0);
}

// Symmetric central-difference macro terrain normal and mean curvature at an explicit horizontal footprint so Band A
// SDF and Band B/C GPU Meshlets agree identically across the 135 m cutout and stay facet-free to the horizon.
void sampleSharedMacroTerrainNormalAndCurvatureChart(SparseSdfGridUniforms grid,
                                                     ColumnContextClipmapBuffer clipmapBuffer, float2 chartXZ,
                                                     float centerElevationMeters, float sampleStepMeters,
                                                     out float3 macroNormalChartUnitOut,
                                                     out float macroCurvatureOut) {
    const float clampedStepMeters = max(sampleStepMeters, 0.25);
    const float eastElevationMeters =
        sampleColumnElevationAndSlope(grid, clipmapBuffer, chartXZ + float2(clampedStepMeters, 0.0)).x;
    const float westElevationMeters =
        sampleColumnElevationAndSlope(grid, clipmapBuffer, chartXZ - float2(clampedStepMeters, 0.0)).x;
    const float southElevationMeters =
        sampleColumnElevationAndSlope(grid, clipmapBuffer, chartXZ + float2(0.0, clampedStepMeters)).x;
    const float northElevationMeters =
        sampleColumnElevationAndSlope(grid, clipmapBuffer, chartXZ - float2(0.0, clampedStepMeters)).x;
    const float inverseSpanMeters = 0.5 / clampedStepMeters;
    const float slopeEast = (eastElevationMeters - westElevationMeters) * inverseSpanMeters;
    const float slopeSouth = (southElevationMeters - northElevationMeters) * inverseSpanMeters;
    macroNormalChartUnitOut = normalize(float3(-slopeEast, 1.0, -slopeSouth));

    // Positive on convex ridges/edges, negative in concave valleys/crevices (units: scaled inverse meters).
    const float averageNeighborElevationMeters =
        0.25 * (eastElevationMeters + westElevationMeters + southElevationMeters + northElevationMeters);
    const float secondDerivativeScale = 1.0 / (clampedStepMeters * clampedStepMeters);
    macroCurvatureOut = clamp((centerElevationMeters - averageNeighborElevationMeters) * secondDerivativeScale * 2.5,
                              -1.5, 1.5);
}

// Samples rotation-invariant fixed-radius 4-cardinal terrace step extrema ONCE per (x, z) column for independent 3D
// undercut terrace ledges (returns float4(0) immediately on non-terrace recipes with zero extra clipmap reads).
// Fixed-radius smooth min/max strictly preserves |grad| <= max(|grad h|) everywhere with zero direction-vector stretch.
float4 sampleHorizontalTerraceStepProfile(SparseSdfGridUniforms grid, ColumnContextClipmapBuffer clipmapBuffer,
                                          float2 chartXZ, float maximumLipOverhangMeters) {
    if (maximumLipOverhangMeters <= 0.05) {
        return float4(0.0, 0.0, 0.0, 0.0);
    }
    const float probeRadiusMeters = clamp(maximumLipOverhangMeters * 1.12, 1.0, 2.35);
    const float eastElevationMeters =
        sampleColumnElevationAndSlope(grid, clipmapBuffer, chartXZ + float2(probeRadiusMeters, 0.0)).x;
    const float westElevationMeters =
        sampleColumnElevationAndSlope(grid, clipmapBuffer, chartXZ - float2(probeRadiusMeters, 0.0)).x;
    const float southElevationMeters =
        sampleColumnElevationAndSlope(grid, clipmapBuffer, chartXZ + float2(0.0, probeRadiusMeters)).x;
    const float northElevationMeters =
        sampleColumnElevationAndSlope(grid, clipmapBuffer, chartXZ - float2(0.0, probeRadiusMeters)).x;
    const float downhillRecessedElevationMeters = polynomialSmoothMin(
        polynomialSmoothMin(eastElevationMeters, westElevationMeters, 0.35),
        polynomialSmoothMin(southElevationMeters, northElevationMeters, 0.35), 0.35);
    const float uphillRimElevationMeters = polynomialSmoothMax(
        polynomialSmoothMax(eastElevationMeters, westElevationMeters, 0.35),
        polynomialSmoothMax(southElevationMeters, northElevationMeters, 0.35), 0.35);
    const float broadSlopeGradient =
        length(float2(eastElevationMeters - westElevationMeters, southElevationMeters - northElevationMeters)) *
        (0.5 / probeRadiusMeters);
    return float4(downhillRecessedElevationMeters, uphillRimElevationMeters, 0.0, max(broadSlopeGradient, 1.0e-3));
}
