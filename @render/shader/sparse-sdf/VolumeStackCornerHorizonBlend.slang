// Smooth 4-corner bilinear and cross-ring stratigraphic horizon optical blender eliminating nearest-neighbor block
// transitions when ColumnContextClipmap corners reference distinct conserved stratigraphy profiles.
#pragma once

#include "sparse-sdf/SparseSdfClipmapSampling.slang"
#include "sparse-sdf/VolumeStackHorizons.slang"
#include "visibility-buffer/VisibilityBarycentricCommon.slang"

struct ColumnContextMetadataCorners {
    uint4 finePackedMetadata;
    float4 fineBilinearWeights;
    uint4 coarsePackedMetadata;
    float4 coarseBilinearWeights;
    float coarseRingBlendWeight;
    bool hasStratigraphyMismatch;
};

GpuColumnContextCell sampleClipmapRingCellAndPackedMetadata(
    ColumnContextClipmapBuffer clipmapBuffer, SparseSdfToroidalCornerQuery ringCorners,
    out uint4 packedMetadataCornersOut, out float4 bilinearWeightsOut) {
    const GpuColumnContextCell cornerCell00 = loadColumnContextCellFromBuffer(clipmapBuffer, ringCorners.index00);
    const GpuColumnContextCell cornerCell10 = loadColumnContextCellFromBuffer(clipmapBuffer, ringCorners.index10);
    const GpuColumnContextCell cornerCell01 = loadColumnContextCellFromBuffer(clipmapBuffer, ringCorners.index01);
    const GpuColumnContextCell cornerCell11 = loadColumnContextCellFromBuffer(clipmapBuffer, ringCorners.index11);
    packedMetadataCornersOut = uint4(cornerCell00.packedMetadata, cornerCell10.packedMetadata,
                                     cornerCell01.packedMetadata, cornerCell11.packedMetadata);
    const float inverseFractionX = 1.0 - ringCorners.bilinearFraction.x;
    const float inverseFractionY = 1.0 - ringCorners.bilinearFraction.y;
    bilinearWeightsOut = float4(inverseFractionX * inverseFractionY, ringCorners.bilinearFraction.x * inverseFractionY,
                                inverseFractionX * ringCorners.bilinearFraction.y,
                                ringCorners.bilinearFraction.x * ringCorners.bilinearFraction.y);
    return blendColumnContextCells(cornerCell00, cornerCell10, cornerCell01, cornerCell11,
                                   ringCorners.bilinearFraction);
}

bool hasStratigraphyIndexMismatch(uint referenceStratigraphyIndex, uint4 packedMetadataCorners) {
    return ((packedMetadataCorners.x >> 10u) & 0x3FFu) != referenceStratigraphyIndex ||
           ((packedMetadataCorners.y >> 10u) & 0x3FFu) != referenceStratigraphyIndex ||
           ((packedMetadataCorners.z >> 10u) & 0x3FFu) != referenceStratigraphyIndex ||
           ((packedMetadataCorners.w >> 10u) & 0x3FFu) != referenceStratigraphyIndex;
}

GpuColumnContextCell sampleColumnContextCellWithMetadataCorners(SparseSdfGridUniforms grid,
                                                                ColumnContextClipmapBuffer clipmapBuffer,
                                                                float2 chartXZ,
                                                                out ColumnContextMetadataCorners metadataCornersOut) {
    const SparseSdfToroidalCornerQuery corners = resolveToroidalClipmapCorners(grid, chartXZ);
    GpuColumnContextCell fineCell = sampleClipmapRingCellAndPackedMetadata(
        clipmapBuffer, corners, metadataCornersOut.finePackedMetadata, metadataCornersOut.fineBilinearWeights);
    metadataCornersOut.coarsePackedMetadata = uint4(fineCell.packedMetadata, fineCell.packedMetadata,
                                                    fineCell.packedMetadata, fineCell.packedMetadata);
    metadataCornersOut.coarseBilinearWeights = float4(1.0, 0.0, 0.0, 0.0);
    metadataCornersOut.coarseRingBlendWeight = 0.0;

    const uint referenceStratigraphyIndex = (metadataCornersOut.finePackedMetadata.x >> 10u) & 0x3FFu;
    bool mismatch = hasStratigraphyIndexMismatch(referenceStratigraphyIndex, metadataCornersOut.finePackedMetadata);

    if (corners.coarseRingBlendWeight > 1.0e-4) {
        const SparseSdfToroidalCornerQuery coarseCorners =
            resolveToroidalClipmapCornersForExactRing(grid, chartXZ, corners.ringIndex + 1u);
        const GpuColumnContextCell coarseCell = sampleClipmapRingCellAndPackedMetadata(
            clipmapBuffer, coarseCorners, metadataCornersOut.coarsePackedMetadata,
            metadataCornersOut.coarseBilinearWeights);
        const float coarseWeight = saturate(corners.coarseRingBlendWeight);
        metadataCornersOut.coarseRingBlendWeight = coarseWeight;
        mismatch = mismatch ||
                   hasStratigraphyIndexMismatch(referenceStratigraphyIndex, metadataCornersOut.coarsePackedMetadata);
        fineCell = lerpColumnContextCells(fineCell, coarseCell, coarseWeight);
    }
    metadataCornersOut.hasStratigraphyMismatch = mismatch;
    return fineCell;
}

GpuColumnContextCell resolveVisibilityColumnContextAndConeRadius(
    SparseSdfGridUniforms grid, ColumnContextClipmapBuffer clipmapBuffer, GeologicalStackRecipeBuffer stackRecipes,
    VisibilityPixelRayFrame rayFrame, float eyeDistanceMeters, float2 chartXZ,
    out float pixelConeRadiusMetersOut, out ColumnContextMetadataCorners metadataCornersOut,
    out GpuGeologicalStackRecipe recipeOut, out uint stratigraphyIndexOut) {
    const float raySpreadPerMeter =
        max(length(rayFrame.rayDerivativeX), length(rayFrame.rayDerivativeY)) / max(length(rayFrame.centerRay), 1.0e-5);
    pixelConeRadiusMetersOut = max(eyeDistanceMeters * raySpreadPerMeter, 1.0e-3);
    const GpuColumnContextCell columnContext =
        sampleColumnContextCellWithMetadataCorners(grid, clipmapBuffer, chartXZ, metadataCornersOut);
    const uint packedMetadata = columnContext.packedMetadata;
    recipeOut = loadGeologicalStackRecipeFromBuffer(stackRecipes, packedMetadata & 0x3FFu);
    stratigraphyIndexOut = (packedMetadata >> 10u) & 0x3FFu;
    return columnContext;
}

StratigraphicHorizonSample blendFourMetadataCornersStratigraphicHorizon(
    VolumeStackStratigraphyBuffer stratigraphyRecords, GpuColumnContextCell columnContext,
    GpuGeologicalStackRecipe recipe, float stratigraphicDepthMeters, float filterWidthMeters,
    uint4 packedMetadataCorners, float4 bilinearWeights, uint centerStratigraphyIndex,
    StratigraphicHorizonSample centerSample) {
    const uint cornerStratigraphyIndices[4] = {
        (packedMetadataCorners.x >> 10u) & 0x3FFu,
        (packedMetadataCorners.y >> 10u) & 0x3FFu,
        (packedMetadataCorners.z >> 10u) & 0x3FFu,
        (packedMetadataCorners.w >> 10u) & 0x3FFu,
    };
    const float cornerWeights[4] = {
        bilinearWeights.x,
        bilinearWeights.y,
        bilinearWeights.z,
        bilinearWeights.w,
    };

    float3 blendedAlbedoRgb = float3(0.0, 0.0, 0.0);
    float blendedRoughness = 0.0;
    float blendedHardness = 0.0;
    float blendedBrittleness = 0.0;
    float blendedBandPhase = 0.0;
    [unroll]
    for (uint cornerIndex = 0u; cornerIndex < 4u; ++cornerIndex) {
        const float cornerWeight = cornerWeights[cornerIndex];
        if (cornerWeight <= 1.0e-5) {
            continue;
        }
        const uint cornerStratigraphyIndex = cornerStratigraphyIndices[cornerIndex];
        const StratigraphicHorizonSample cornerSample =
            cornerStratigraphyIndex == centerStratigraphyIndex
                ? centerSample
                : evaluateStratigraphicHorizons3D(stratigraphyRecords, cornerStratigraphyIndex, columnContext, recipe,
                                                  stratigraphicDepthMeters, filterWidthMeters, true);
        blendedAlbedoRgb += cornerSample.linearAlbedoRgb * cornerWeight;
        blendedRoughness += cornerSample.roughness * cornerWeight;
        blendedHardness += cornerSample.hardness * cornerWeight;
        blendedBrittleness += cornerSample.brittleness * cornerWeight;
        blendedBandPhase += cornerSample.stratigraphicBandPhase * cornerWeight;
    }

    StratigraphicHorizonSample blended = centerSample;
    blended.linearAlbedoRgb = blendedAlbedoRgb;
    blended.roughness = blendedRoughness;
    blended.hardness = blendedHardness;
    blended.brittleness = blendedBrittleness;
    blended.stratigraphicBandPhase = blendedBandPhase;
    return blended;
}

StratigraphicHorizonSample blendStratigraphicHorizonSampleAcrossMetadataCorners(
    VolumeStackStratigraphyBuffer stratigraphyRecords, GpuColumnContextCell columnContext,
    GpuGeologicalStackRecipe recipe, float stratigraphicDepthMeters, float filterWidthMeters,
    ColumnContextMetadataCorners metadataCorners, StratigraphicHorizonSample centerSample) {
    if (!metadataCorners.hasStratigraphyMismatch) {
        return centerSample;
    }

    const uint centerStratigraphyIndex = (columnContext.packedMetadata >> 10u) & 0x3FFu;
    StratigraphicHorizonSample blended = blendFourMetadataCornersStratigraphicHorizon(
        stratigraphyRecords, columnContext, recipe, stratigraphicDepthMeters, filterWidthMeters,
        metadataCorners.finePackedMetadata, metadataCorners.fineBilinearWeights, centerStratigraphyIndex, centerSample);

    if (metadataCorners.coarseRingBlendWeight > 1.0e-4) {
        const StratigraphicHorizonSample coarseSample = blendFourMetadataCornersStratigraphicHorizon(
            stratigraphyRecords, columnContext, recipe, stratigraphicDepthMeters, filterWidthMeters,
            metadataCorners.coarsePackedMetadata, metadataCorners.coarseBilinearWeights, centerStratigraphyIndex,
            centerSample);
        const float coarseWeight = saturate(metadataCorners.coarseRingBlendWeight);
        blended.linearAlbedoRgb = lerp(blended.linearAlbedoRgb, coarseSample.linearAlbedoRgb, coarseWeight);
        blended.roughness = lerp(blended.roughness, coarseSample.roughness, coarseWeight);
        blended.hardness = lerp(blended.hardness, coarseSample.hardness, coarseWeight);
        blended.brittleness = lerp(blended.brittleness, coarseSample.brittleness, coarseWeight);
        blended.stratigraphicBandPhase =
            lerp(blended.stratigraphicBandPhase, coarseSample.stratigraphicBandPhase, coarseWeight);
    }
    return blended;
}
