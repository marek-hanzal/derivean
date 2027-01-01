// Elevation, slope, molten flag, and live 2048x2048 R32_FLOAT Meso heightfield sampling helpers for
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

float sampleClipmapSolidElevationForCorners(ColumnContextClipmapBuffer columnContextClipmap,
                                            SparseSdfToroidalCornerQuery corners, out float slopeOut,
                                            out uint moltenFlagOut, out uint liveOverrideFlagOut) {
    float elevation00, slope00, elevation10, slope10, elevation01, slope01, elevation11, slope11;
    uint metadata00, metadata10, metadata01, metadata11;
    loadTerrainClipmapElevationSlopeAndFlags(columnContextClipmap, corners.index00, elevation00, slope00, metadata00);
    loadTerrainClipmapElevationSlopeAndFlags(columnContextClipmap, corners.index10, elevation10, slope10, metadata10);
    loadTerrainClipmapElevationSlopeAndFlags(columnContextClipmap, corners.index01, elevation01, slope01, metadata01);
    loadTerrainClipmapElevationSlopeAndFlags(columnContextClipmap, corners.index11, elevation11, slope11, metadata11);
    const float weight00 = (1.0 - corners.bilinearFraction.x) * (1.0 - corners.bilinearFraction.y);
    const float weight10 = corners.bilinearFraction.x * (1.0 - corners.bilinearFraction.y);
    const float weight01 = (1.0 - corners.bilinearFraction.x) * corners.bilinearFraction.y;
    const float weight11 = corners.bilinearFraction.x * corners.bilinearFraction.y;
    slopeOut = slope00 * weight00 + slope10 * weight10 + slope01 * weight01 + slope11 * weight11;
    const uint combinedFlags = ((metadata00 | metadata10 | metadata01 | metadata11) >> 24u) & 0xFFu;
    moltenFlagOut = (combinedFlags & sparseSdfColumnFlagMoltenPlate) != 0u ? 1u : 0u;
    liveOverrideFlagOut = (combinedFlags & sparseSdfColumnFlagLiveDepositedOverride) != 0u ? 1u : 0u;
    return elevation00 * weight00 + elevation10 * weight10 + elevation01 * weight01 + elevation11 * weight11;
}

float sampleTerrainMeshletSolidElevationMeters(ColumnContextClipmapBuffer columnContextClipmap,
                                               SparseSdfGridUniforms gridUniforms, Sampler2DArray mesoElevationArray,
                                               MesoTilePoolUniforms mesoTilePoolUniforms, float2 chartPositionMeters,
                                               float vertexSpacingMeters, out float slopeOut, out uint moltenFlagOut) {
    const SparseSdfToroidalCornerQuery fineCorners = resolveToroidalClipmapCorners(gridUniforms, chartPositionMeters);
    float fineSlope = 0.0;
    uint fineMolten = 0u;
    uint fineLiveOverride = 0u;
    float resolvedElevation =
        sampleClipmapSolidElevationForCorners(columnContextClipmap, fineCorners, fineSlope, fineMolten,
                                              fineLiveOverride);
    float resolvedSlope = fineSlope;
    uint resolvedMolten = fineMolten;
    uint resolvedLiveOverride = fineLiveOverride;

    if (fineCorners.coarseRingBlendWeight > 1.0e-4) {
        const SparseSdfToroidalCornerQuery coarseCorners = resolveToroidalClipmapCornersForExactRing(
            gridUniforms, chartPositionMeters, fineCorners.ringIndex + 1u);
        float coarseSlope = 0.0;
        uint coarseMolten = 0u;
        uint coarseLiveOverride = 0u;
        const float coarseElevation = sampleClipmapSolidElevationForCorners(
            columnContextClipmap, coarseCorners, coarseSlope, coarseMolten, coarseLiveOverride);
        resolvedElevation = lerp(resolvedElevation, coarseElevation, fineCorners.coarseRingBlendWeight);
        resolvedSlope = lerp(resolvedSlope, coarseSlope, fineCorners.coarseRingBlendWeight);
        resolvedMolten = (resolvedMolten | coarseMolten);
        resolvedLiveOverride = (resolvedLiveOverride | coarseLiveOverride);
    }

    // Near-field Clipmap Rings 0..4 (< 2 km) read ColumnContextClipmap (already composited with Meso delta in place,
    // keeping 0.000 m Band A<->B parity and preserving crisp sub-100m pillars/cliffs). Across Clipmap Ring 4->5
    // (continuousClipmapRing 4.1..4.9), smoothly transition to direct 2048x2048 R32_FLOAT (5.88 m/texel) Meso elevation
    // for crisp distant silhouettes! Strictly independent of meshlet vertexSpacingMeters so Ring r and Ring r+1
    // evaluate bit-identical elevations on every shared ring boundary vertex (zero cracks!).
    if (resolvedLiveOverride == 0u && mesoTilePoolUniforms.blendWidthsSpacingAndActive.w > 0.5) {
        const float continuousClipmapRing = float(fineCorners.ringIndex) + fineCorners.coarseRingBlendWeight;
        const float farMesoDetailGate = smoothstep(4.1, 4.9, continuousClipmapRing);
        if (farMesoDetailGate > 1.0e-4) {
            const LiveMesoElevationSample mesoSample = sampleLiveMesoElevationAndNormal(
                mesoElevationArray, mesoTilePoolUniforms, chartPositionMeters, 6.0);
            const float directWeight = mesoSample.blendWeight * farMesoDetailGate;
            if (directWeight > 1.0e-5) {
                resolvedElevation = lerp(resolvedElevation, mesoSample.elevationMeters, directWeight);
                resolvedSlope = lerp(resolvedSlope, max(resolvedSlope, mesoSample.slopeMagnitude), directWeight);
            }
        }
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
