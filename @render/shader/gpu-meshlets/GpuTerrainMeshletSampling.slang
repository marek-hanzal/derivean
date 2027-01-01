// Elevation, slope, molten flag, and exact two-scale 2048x2048 Meso heightfield delta sampling helpers for
// BuildGpuTerrainMeshlets.comp.slang. Keeps both shader files strictly <= 250 lines with zero abbreviations.
#pragma once

#include "gpu-meshlets/GpuTerrainMeshletShared.slang"
#include "meso-evolution/SampleLiveMesoTilePool.slang"
#include "sparse-sdf/SparseSdfClipmapSampling.slang"

// Field-only clipmap loader: reads ONLY elevationAndWater (16B @ offset 0) + packedMetadata (4B @ offset 164)
// instead of copying the full 176B GpuColumnContextCell (8.8x bandwidth reduction during meshlet synthesis).
void loadTerrainClipmapElevationSlopeAndFlags(ColumnContextClipmapBuffer columnContextClipmap, uint cellIndex,
                                              out float solidBedElevationOut, out float slopeOut,
                                              out uint packedMetadataOut) {
#ifdef DERIVEAN_DXIL
    const uint baseByteOffset = cellIndex * sparseSdfColumnContextCellByteStride;
    const float4 elevationAndWater = columnContextClipmap.Load<float4>(baseByteOffset);
    solidBedElevationOut = elevationAndWater.x;
    slopeOut = elevationAndWater.w;
    packedMetadataOut = columnContextClipmap.Load(baseByteOffset + 164u);
#else
    const float4 elevationAndWater = columnContextClipmap[cellIndex].elevationAndWater;
    solidBedElevationOut = elevationAndWater.x;
    slopeOut = elevationAndWater.w;
    packedMetadataOut = columnContextClipmap[cellIndex].packedMetadata;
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
                                            SparseSdfToroidalCornerQuery corners, out float slopeOut,
                                            out uint moltenFlagOut, out uint liveOverrideFlagOut) {
    float elevation00, slope00, elevation10, slope10, elevation01, slope01, elevation11, slope11;
    uint metadata00, metadata10, metadata01, metadata11;
    loadTerrainClipmapElevationSlopeAndFlags(columnContextClipmap, corners.index00, elevation00, slope00, metadata00);
    loadTerrainClipmapElevationSlopeAndFlags(columnContextClipmap, corners.index10, elevation10, slope10, metadata10);
    loadTerrainClipmapElevationSlopeAndFlags(columnContextClipmap, corners.index01, elevation01, slope01, metadata01);
    loadTerrainClipmapElevationSlopeAndFlags(columnContextClipmap, corners.index11, elevation11, slope11, metadata11);

    const uint combinedFlags = ((metadata00 | metadata10 | metadata01 | metadata11) >> 24u) & 0xFFu;
    moltenFlagOut = (combinedFlags & sparseSdfColumnFlagMoltenPlate) != 0u ? 1u : 0u;
    liveOverrideFlagOut = (combinedFlags & sparseSdfColumnFlagLiveDepositedOverride) != 0u ? 1u : 0u;

    // Two-scale high-resolution Meso reconstruction on coarse Clipmap Rings 3..8 (>= 14 m spacing): subtract the
    // exact cell-center Meso delta baked by ApplyMesoSurfaceToClipmap on affected rings (3..6) to recover exact raw
    // clipmap height, then add full 2048x2048 (5.88 m/texel) Meso delta at chartPositionMeters! Eliminates both
    // 32 m/96 m clipmap downsampling blur AND Ring 4->5 100 m seed popping while preserving 0.0000 m Band A parity
    // on Rings 0..2 (<= 5.0 m spacing) and bit-identical Ring r / Ring r+1 border heights!
    const bool applyHighResolutionMesoResidual =
        (corners.ringIndex >= 3u) && (liveOverrideFlagOut == 0u) &&
        (mesoTilePoolUniforms.blendWidthsSpacingAndActive.w > 0.5);
    float fineMesoDeltaMeters = 0.0;
    if (applyHighResolutionMesoResidual) {
        float centerBlendWeight = 0.0;
        fineMesoDeltaMeters = sampleWeightedMesoDeltaForMeshletPoint(
            mesoElevationDeltaArray, mesoTilePoolUniforms, chartPositionMeters, centerBlendWeight);
        if (corners.ringIndex < 7u) {
            const float4 ringDescriptor = gridUniforms.clipmapRingOriginsAndSpacing[corners.ringIndex];
            const float spacingMeters = max(ringDescriptor.z, 0.5);
            const float2 corner00Meters = ringDescriptor.xy + float2(corners.baseCell) * spacingMeters;
            float unusedWeight = 0.0;
            if ((((metadata00 >> 24u) & sparseSdfColumnFlagLiveDepositedOverride) == 0u)) {
                elevation00 -= sampleWeightedMesoDeltaForMeshletPoint(
                    mesoElevationDeltaArray, mesoTilePoolUniforms, corner00Meters, unusedWeight);
            }
            if ((((metadata10 >> 24u) & sparseSdfColumnFlagLiveDepositedOverride) == 0u)) {
                elevation10 -= sampleWeightedMesoDeltaForMeshletPoint(
                    mesoElevationDeltaArray, mesoTilePoolUniforms, corner00Meters + float2(spacingMeters, 0.0),
                    unusedWeight);
            }
            if ((((metadata01 >> 24u) & sparseSdfColumnFlagLiveDepositedOverride) == 0u)) {
                elevation01 -= sampleWeightedMesoDeltaForMeshletPoint(
                    mesoElevationDeltaArray, mesoTilePoolUniforms, corner00Meters + float2(0.0, spacingMeters),
                    unusedWeight);
            }
            if ((((metadata11 >> 24u) & sparseSdfColumnFlagLiveDepositedOverride) == 0u)) {
                elevation11 -= sampleWeightedMesoDeltaForMeshletPoint(
                    mesoElevationDeltaArray, mesoTilePoolUniforms,
                    corner00Meters + float2(spacingMeters, spacingMeters), unusedWeight);
            }
        }
    }

    const float weight00 = (1.0 - corners.bilinearFraction.x) * (1.0 - corners.bilinearFraction.y);
    const float weight10 = corners.bilinearFraction.x * (1.0 - corners.bilinearFraction.y);
    const float weight01 = (1.0 - corners.bilinearFraction.x) * corners.bilinearFraction.y;
    const float weight11 = corners.bilinearFraction.x * corners.bilinearFraction.y;
    slopeOut = slope00 * weight00 + slope10 * weight10 + slope01 * weight01 + slope11 * weight11;
    return elevation00 * weight00 + elevation10 * weight10 + elevation01 * weight01 + elevation11 * weight11 +
           fineMesoDeltaMeters;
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
        fineCorners, fineSlope, fineMolten, fineLiveOverride);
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
            coarseCorners, coarseSlope, coarseMolten, coarseLiveOverride);
        resolvedElevation = lerp(resolvedElevation, coarseElevation, fineCorners.coarseRingBlendWeight);
        resolvedSlope = lerp(resolvedSlope, coarseSlope, fineCorners.coarseRingBlendWeight);
        resolvedMolten = (resolvedMolten | coarseMolten);
    }

    slopeOut = resolvedSlope;
    moltenFlagOut = resolvedMolten;
    return resolvedElevation;
}

float computeCoarseParentElevationDeltaMeters(float centerElevation, uint eastIndex, uint southIndex, bool hasOuterRing,
                                              float westElevation, float eastElevation, float northElevation,
                                              float southElevation, float diagonalNorthEast, float diagonalSouthWest) {
    if (!hasOuterRing) {
        return 0.0;
    }
    const bool eastOdd = ((eastIndex & 1u) != 0u);
    const bool southOdd = ((southIndex & 1u) != 0u);
    if (!eastOdd && !southOdd) {
        return 0.0;
    }
    if (eastOdd && !southOdd) {
        return 0.5 * (westElevation + eastElevation) - centerElevation;
    }
    if (!eastOdd && southOdd) {
        return 0.5 * (northElevation + southElevation) - centerElevation;
    }
    return 0.5 * (diagonalNorthEast + diagonalSouthWest) - centerElevation;
}

GpuTerrainMeshletDescriptor buildTerrainMeshletDescriptor(float3 sphereCenter, float maximumRadiusSquared,
                                                          float3 normalSum, uint validTriangleCount,
                                                          float minimumNormalDot, float minimumElevation,
                                                          float maximumElevation, float maximumAbsMorphDelta,
                                                          float skirtDropMeters, float meshletWestMeters,
                                                          float meshletNorthMeters, float meshletEdgeMeters,
                                                          uint ringIndex, uint anyMolten, bool stitchWest,
                                                          bool stitchEast, bool stitchNorth, bool stitchSouth) {
    const float normalSumLength = length(normalSum);
    const float3 coneAxisUnit = normalSumLength > 1.0e-5 ? (normalSum / normalSumLength) : float3(0.0, 1.0, 0.0);
    const float boundingRadiusMeters =
        sqrt(maximumRadiusSquared) + skirtDropMeters + maximumAbsMorphDelta + (anyMolten != 0u ? 1.0 : 0.25);
    const bool hasStitchedOuterBorder = stitchWest || stitchEast || stitchNorth || stitchSouth;
    const bool hasSteepVerticalRelief = (maximumElevation - minimumElevation) > (meshletEdgeMeters * 0.5);
    float coneCutoffSinAngle = 2.0;
    if (anyMolten == 0u && !hasStitchedOuterBorder && !hasSteepVerticalRelief && validTriangleCount > 0u &&
        minimumNormalDot > 0.35 && maximumAbsMorphDelta < (meshletEdgeMeters * 0.005)) {
        coneCutoffSinAngle = sqrt(max(1.0 - minimumNormalDot * minimumNormalDot, 0.0)) + 0.06;
    }

    uint descriptorFlags = gpuTerrainDescriptorFlagActive;
    descriptorFlags |= stitchWest ? gpuTerrainDescriptorFlagOuterWest : 0u;
    descriptorFlags |= stitchEast ? gpuTerrainDescriptorFlagOuterEast : 0u;
    descriptorFlags |= stitchNorth ? gpuTerrainDescriptorFlagOuterNorth : 0u;
    descriptorFlags |= stitchSouth ? gpuTerrainDescriptorFlagOuterSouth : 0u;
    descriptorFlags |= (anyMolten != 0u) ? gpuTerrainDescriptorFlagHasMoltenPlate : 0u;

    GpuTerrainMeshletDescriptor descriptor;
    descriptor.projectedBoundingSphere = float4(sphereCenter, boundingRadiusMeters);
    descriptor.backfaceNormalCone = float4(coneAxisUnit, coneCutoffSinAngle);
    descriptor.chartOriginEdgeAndRing =
        float4(meshletWestMeters, meshletNorthMeters, meshletEdgeMeters, asfloat(ringIndex));
    descriptor.elevationBoundsAndFlags = float4(minimumElevation - maximumAbsMorphDelta,
                                                maximumElevation + maximumAbsMorphDelta, boundingRadiusMeters,
                                                asfloat(descriptorFlags));
    return descriptor;
}
