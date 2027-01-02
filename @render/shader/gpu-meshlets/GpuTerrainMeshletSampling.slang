// Elevation, slope, molten flag, and exact two-scale 2048x2048 Meso heightfield delta sampling helpers for
// BuildGpuTerrainMeshlets.comp.slang. Keeps both shader files strictly <= 250 lines with zero abbreviations.
#pragma once

#include "gpu-meshlets/GpuTerrainMeshletShared.slang"
#include "meso-evolution/SampleLiveMesoTilePool.slang"
#include "sparse-sdf/SparseSdfClipmapSampling.slang"

// Field-only clipmap loader: reads ONLY elevationAndWater (16B @ offset 0) + packedMetadata (4B @ offset 164) +
// appliedMesoDeltaMeters (4B @ offset 176) instead of copying the full 192B GpuColumnContextCell.
void loadTerrainClipmapElevationSlopeAndFlags(ColumnContextClipmapBuffer columnContextClipmap, uint cellIndex,
                                              out float solidBedElevationOut, out float slopeOut,
                                              out uint packedMetadataOut, out float appliedMesoDeltaOut) {
#ifdef DERIVEAN_DXIL
    const uint baseByteOffset = cellIndex * sparseSdfColumnContextCellByteStride;
    const float4 elevationAndWater = columnContextClipmap.Load<float4>(baseByteOffset);
    solidBedElevationOut = elevationAndWater.x;
    slopeOut = elevationAndWater.w;
    packedMetadataOut = columnContextClipmap.Load(baseByteOffset + 164u);
    appliedMesoDeltaOut = asfloat(columnContextClipmap.Load(baseByteOffset + 176u));
#else
    const float4 elevationAndWater = columnContextClipmap[cellIndex].elevationAndWater;
    solidBedElevationOut = elevationAndWater.x;
    slopeOut = elevationAndWater.w;
    packedMetadataOut = columnContextClipmap[cellIndex].packedMetadata;
    appliedMesoDeltaOut = columnContextClipmap[cellIndex].mesoElevationAndSlopeDelta.x;
#endif
}

float sampleWeightedMesoDeltaForMeshletPoint(Sampler2DArray mesoElevationDeltaArray,
                                             MesoTilePoolUniforms mesoTilePoolUniforms, float2 chartPositionMeters,
                                             out float blendWeightOut) {
    const LiveMesoPoolQuadrantWeights weights =
        evaluateLiveMesoPoolQuadrantWeights(mesoTilePoolUniforms, chartPositionMeters);
    blendWeightOut = weights.blendWeight;
    if (weights.blendWeight <= 1.0e-5) {
        return 0.0;
    }
    return sampleLiveMesoSingleHeight(mesoElevationDeltaArray, mesoTilePoolUniforms, weights, chartPositionMeters) *
           weights.blendWeight;
}

float sampleClipmapSolidElevationForCorners(ColumnContextClipmapBuffer columnContextClipmap,
                                            SparseSdfGridUniforms gridUniforms, Sampler2DArray mesoElevationDeltaArray,
                                            MesoTilePoolUniforms mesoTilePoolUniforms, float2 chartPositionMeters,
                                            float vertexSpacingMeters, SparseSdfToroidalCornerQuery corners,
                                            out float slopeOut, out uint moltenFlagOut, out uint liveOverrideFlagOut) {
    float elevation00, slope00, elevation10, slope10, elevation01, slope01, elevation11, slope11;
    float mesoDelta00, mesoDelta10, mesoDelta01, mesoDelta11;
    uint metadata00, metadata10, metadata01, metadata11;
    loadTerrainClipmapElevationSlopeAndFlags(
        columnContextClipmap, corners.index00, elevation00, slope00, metadata00, mesoDelta00);
    loadTerrainClipmapElevationSlopeAndFlags(
        columnContextClipmap, corners.index10, elevation10, slope10, metadata10, mesoDelta10);
    loadTerrainClipmapElevationSlopeAndFlags(
        columnContextClipmap, corners.index01, elevation01, slope01, metadata01, mesoDelta01);
    loadTerrainClipmapElevationSlopeAndFlags(
        columnContextClipmap, corners.index11, elevation11, slope11, metadata11, mesoDelta11);

    const uint combinedFlags = ((metadata00 | metadata10 | metadata01 | metadata11) >> 24u) & 0xFFu;
    moltenFlagOut = (combinedFlags & sparseSdfColumnFlagMoltenPlate) != 0u ? 1u : 0u;
    liveOverrideFlagOut = (combinedFlags & sparseSdfColumnFlagLiveDepositedOverride) != 0u ? 1u : 0u;

    const float weight00 = (1.0 - corners.bilinearFraction.x) * (1.0 - corners.bilinearFraction.y);
    const float weight10 = corners.bilinearFraction.x * (1.0 - corners.bilinearFraction.y);
    const float weight01 = (1.0 - corners.bilinearFraction.x) * corners.bilinearFraction.y;
    const float weight11 = corners.bilinearFraction.x * corners.bilinearFraction.y;

    const float override00 = (((metadata00 >> 24u) & sparseSdfColumnFlagLiveDepositedOverride) != 0u) ? 1.0 : 0.0;
    const float override10 = (((metadata10 >> 24u) & sparseSdfColumnFlagLiveDepositedOverride) != 0u) ? 1.0 : 0.0;
    const float override01 = (((metadata01 >> 24u) & sparseSdfColumnFlagLiveDepositedOverride) != 0u) ? 1.0 : 0.0;
    const float override11 = (((metadata11 >> 24u) & sparseSdfColumnFlagLiveDepositedOverride) != 0u) ? 1.0 : 0.0;
    const float overrideWeight =
        override00 * weight00 + override10 * weight10 + override01 * weight01 + override11 * weight11;

    // Two-scale high-resolution Meso reconstruction across ALL rings (0..8) with per-corner override decoupling:
    // each non-override corner subtracts its own stored appliedMesoDeltaMeters independently of neighbor corners,
    // and the hardware-bilinear 2048x2048 (5.88 m/texel) zero-mean Meso delta is weighted by (1 - overrideWeight)
    // and damped smoothly as a single-valued function of horizontal distance from the observer (matching the range
    // where adaptive vertex spacing exceeds 5.88..24 m) so adjacent patches at different quadtree levels or morph
    // factors evaluate bit-identical elevations on every shared edge (0.000 m Meso seam step).
    float fineMesoDeltaMeters = 0.0;
    if (mesoTilePoolUniforms.blendWidthsSpacingAndActive.w > 0.5) {
        if (override00 < 0.5) {
            elevation00 -= mesoDelta00;
        }
        if (override10 < 0.5) {
            elevation10 -= mesoDelta10;
        }
        if (override01 < 0.5) {
            elevation01 -= mesoDelta01;
        }
        if (override11 < 0.5) {
            elevation11 -= mesoDelta11;
        }
        const float observerHorizontalDistanceMeters =
            length(chartPositionMeters - gridUniforms.observerChartAndElapsedSeconds.xz);
        const float mesoFrequencyWeight = 1.0 - smoothstep(1400.0, 5600.0, observerHorizontalDistanceMeters);
        const float combinedMesoWeight = (1.0 - overrideWeight) * mesoFrequencyWeight;
        if (combinedMesoWeight > 1.0e-5) {
            float centerBlendWeight = 0.0;
            fineMesoDeltaMeters =
                sampleWeightedMesoDeltaForMeshletPoint(
                    mesoElevationDeltaArray, mesoTilePoolUniforms, chartPositionMeters, centerBlendWeight) *
                combinedMesoWeight;
        }
    }

    slopeOut = slope00 * weight00 + slope10 * weight10 + slope01 * weight01 + slope11 * weight11;
    const float reconstructedBaseElevation = evaluateSubcellClipmapElevationMeters(
        columnContextClipmap, corners, elevation00, elevation10, elevation01, elevation11, 1.0 - overrideWeight);
    return reconstructedBaseElevation + fineMesoDeltaMeters;
}

float sampleTerrainMeshletSolidElevationMeters(ColumnContextClipmapBuffer columnContextClipmap,
                                               SparseSdfGridUniforms gridUniforms,
                                               Sampler2DArray mesoElevationDeltaArray,
                                               MesoTilePoolUniforms mesoTilePoolUniforms, float2 chartPositionMeters,
                                               float vertexSpacingMeters, out float slopeOut, out uint moltenFlagOut) {
    const SparseSdfToroidalCornerQuery fineCorners = resolveToroidalClipmapCorners(gridUniforms, chartPositionMeters);
    float fineSlope = 0.0;
    uint fineMolten = 0u;
    uint fineLiveOverride = 0u;
    float resolvedElevation = sampleClipmapSolidElevationForCorners(
        columnContextClipmap, gridUniforms, mesoElevationDeltaArray, mesoTilePoolUniforms, chartPositionMeters,
        vertexSpacingMeters, fineCorners, fineSlope, fineMolten, fineLiveOverride);
    float resolvedSlope = fineSlope;
    uint resolvedMolten = fineMolten;

    if (fineCorners.coarseRingBlendWeight > 1.0e-4) {
        const SparseSdfToroidalCornerQuery coarseCorners = resolveToroidalClipmapCornersForExactRing(
            gridUniforms, chartPositionMeters, fineCorners.ringIndex + 1u);
        float coarseSlope = 0.0;
        uint coarseMolten = 0u;
        uint coarseLiveOverride = 0u;
        const float coarseElevation = sampleClipmapSolidElevationForCorners(
            columnContextClipmap, gridUniforms, mesoElevationDeltaArray, mesoTilePoolUniforms, chartPositionMeters,
            vertexSpacingMeters, coarseCorners, coarseSlope, coarseMolten, coarseLiveOverride);
        resolvedElevation = lerp(resolvedElevation, coarseElevation, fineCorners.coarseRingBlendWeight);
        resolvedSlope = lerp(resolvedSlope, coarseSlope, fineCorners.coarseRingBlendWeight);
        resolvedMolten = (resolvedMolten | coarseMolten);
    }

    slopeOut = resolvedSlope;
    moltenFlagOut = resolvedMolten;
    return resolvedElevation;
}

GpuTerrainMeshletDescriptor buildTerrainMeshletDescriptor(float3 sphereCenter, float maximumRadiusSquared,
                                                          float3 normalSum, uint validTriangleCount,
                                                          float minimumNormalDot, float minimumElevation,
                                                          float maximumElevation, float skirtDropMeters,
                                                          float meshletWestMeters, float meshletNorthMeters,
                                                          float meshletEdgeMeters, uint ringIndex, uint anyMolten,
                                                          bool stitchWest, bool stitchEast, bool stitchNorth,
                                                          bool stitchSouth) {
    const float normalSumLength = length(normalSum);
    const float3 coneAxisUnit = normalSumLength > 1.0e-5 ? (normalSum / normalSumLength) : float3(0.0, 1.0, 0.0);
    const float boundingRadiusMeters =
        sqrt(maximumRadiusSquared) + skirtDropMeters + (anyMolten != 0u ? 1.0 : 0.25);
    const bool hasStitchedOuterBorder = stitchWest || stitchEast || stitchNorth || stitchSouth;
    const bool hasSteepVerticalRelief = (maximumElevation - minimumElevation) > (meshletEdgeMeters * 0.5);
    float coneCutoffSinAngle = 2.0;
    if (anyMolten == 0u && !hasStitchedOuterBorder && !hasSteepVerticalRelief && validTriangleCount > 0u &&
        minimumNormalDot > 0.35) {
        coneCutoffSinAngle = sqrt(max(1.0 - minimumNormalDot * minimumNormalDot, 0.0)) + 0.06;
    }

    uint descriptorFlags = gpuTerrainDescriptorFlagActive;
    descriptorFlags |= stitchWest ? gpuTerrainDescriptorFlagOuterWest : 0u;
    descriptorFlags |= stitchEast ? gpuTerrainDescriptorFlagOuterEast : 0u;
    descriptorFlags |= stitchNorth ? gpuTerrainDescriptorFlagOuterNorth : 0u;
    descriptorFlags |= stitchSouth ? gpuTerrainDescriptorFlagOuterSouth : 0u;
    descriptorFlags |= (anyMolten != 0u) ? gpuTerrainDescriptorFlagHasMoltenPlate : 0u;

    const float boundedMinimumElevation =
        clamp(minimumElevation, -maximumSafeHalfFloatRadiance, maximumSafeHalfFloatRadiance);
    const float boundedMaximumElevation =
        clamp(maximumElevation, -maximumSafeHalfFloatRadiance, maximumSafeHalfFloatRadiance);
    const uint packedElevationBounds =
        (f32tof16(boundedMinimumElevation) & 0xFFFFu) | ((f32tof16(boundedMaximumElevation) & 0xFFFFu) << 16u);

    GpuTerrainMeshletDescriptor descriptor;
    descriptor.projectedBoundingSphere = float4(sphereCenter, boundingRadiusMeters);
    descriptor.chartOriginEdgeAndRing =
        float4(meshletWestMeters, meshletNorthMeters, meshletEdgeMeters, asfloat(ringIndex));
    descriptor.packedConeElevationAndFlags = uint4(
        packOctahedralNormalSnorm16x2(coneAxisUnit), asuint(coneCutoffSinAngle), packedElevationBounds, descriptorFlags);
    return descriptor;
}
