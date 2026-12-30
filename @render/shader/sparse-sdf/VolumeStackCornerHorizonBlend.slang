// Smooth 4-corner bilinear and cross-ring stratigraphic horizon optical blender eliminating nearest-neighbor block
// transitions when ColumnContextClipmap corners reference distinct conserved stratigraphy profiles.
#pragma once

#include "sparse-sdf/SparseSdfClipmapSampling.slang"
#include "sparse-sdf/VolumeStackHorizons.slang"
#include "visibility-buffer/VisibilityBarycentricCommon.slang"

struct ColumnContextMetadataCorners {
    uint4 finePackedMetadata;
    float4 fineBilinearWeights;
    uint coarsePackedMetadata;
    float coarseRingBlendWeight;
    bool hasStratigraphyMismatch;
};

GpuColumnContextCell sampleColumnContextCellWithMetadataCorners(SparseSdfGridUniforms grid,
                                                                ColumnContextClipmapBuffer clipmapBuffer,
                                                                float2 chartXZ,
                                                                out ColumnContextMetadataCorners metadataCornersOut) {
    const SparseSdfToroidalCornerQuery corners = resolveToroidalClipmapCorners(grid, chartXZ);
    const GpuColumnContextCell cell00 = loadColumnContextCellFromBuffer(clipmapBuffer, corners.index00);
    const GpuColumnContextCell cell10 = loadColumnContextCellFromBuffer(clipmapBuffer, corners.index10);
    const GpuColumnContextCell cell01 = loadColumnContextCellFromBuffer(clipmapBuffer, corners.index01);
    const GpuColumnContextCell cell11 = loadColumnContextCellFromBuffer(clipmapBuffer, corners.index11);
    GpuColumnContextCell fineCell = blendColumnContextCells(cell00, cell10, cell01, cell11, corners.bilinearFraction);

    const float weight00 = (1.0 - corners.bilinearFraction.x) * (1.0 - corners.bilinearFraction.y);
    const float weight10 = corners.bilinearFraction.x * (1.0 - corners.bilinearFraction.y);
    const float weight01 = (1.0 - corners.bilinearFraction.x) * corners.bilinearFraction.y;
    const float weight11 = corners.bilinearFraction.x * corners.bilinearFraction.y;

    metadataCornersOut.finePackedMetadata =
        uint4(cell00.packedMetadata, cell10.packedMetadata, cell01.packedMetadata, cell11.packedMetadata);
    metadataCornersOut.fineBilinearWeights = float4(weight00, weight10, weight01, weight11);
    metadataCornersOut.coarsePackedMetadata = fineCell.packedMetadata;
    metadataCornersOut.coarseRingBlendWeight = 0.0;

    const uint stratigraphy00 = (cell00.packedMetadata >> 10u) & 0x3FFu;
    const uint stratigraphy10 = (cell10.packedMetadata >> 10u) & 0x3FFu;
    const uint stratigraphy01 = (cell01.packedMetadata >> 10u) & 0x3FFu;
    const uint stratigraphy11 = (cell11.packedMetadata >> 10u) & 0x3FFu;
    bool mismatch = (stratigraphy00 != stratigraphy10) || (stratigraphy00 != stratigraphy01) ||
                    (stratigraphy00 != stratigraphy11);

    if (corners.coarseRingBlendWeight > 1.0e-4) {
        const GpuColumnContextCell coarseCell =
            sampleExactRingColumnContextCell(grid, clipmapBuffer, chartXZ, corners.ringIndex + 1u);
        const float coarseWeight = saturate(corners.coarseRingBlendWeight);
        metadataCornersOut.coarsePackedMetadata = coarseCell.packedMetadata;
        metadataCornersOut.coarseRingBlendWeight = coarseWeight;
        const uint coarseStratigraphy = (coarseCell.packedMetadata >> 10u) & 0x3FFu;
        mismatch = mismatch || (stratigraphy00 != coarseStratigraphy);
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

StratigraphicHorizonSample blendStratigraphicHorizonSampleAcrossMetadataCorners(
    VolumeStackStratigraphyBuffer stratigraphyRecords, GpuColumnContextCell columnContext,
    GpuGeologicalStackRecipe recipe, float stratigraphicDepthMeters, float filterWidthMeters,
    ColumnContextMetadataCorners metadataCorners, StratigraphicHorizonSample centerSample) {
    if (!metadataCorners.hasStratigraphyMismatch) {
        return centerSample;
    }

    const uint centerStratigraphyIndex = (columnContext.packedMetadata >> 10u) & 0x3FFu;
    const uint cornerStratigraphyIndices[4] = {
        (metadataCorners.finePackedMetadata.x >> 10u) & 0x3FFu,
        (metadataCorners.finePackedMetadata.y >> 10u) & 0x3FFu,
        (metadataCorners.finePackedMetadata.z >> 10u) & 0x3FFu,
        (metadataCorners.finePackedMetadata.w >> 10u) & 0x3FFu,
    };
    const float cornerWeights[4] = {
        metadataCorners.fineBilinearWeights.x,
        metadataCorners.fineBilinearWeights.y,
        metadataCorners.fineBilinearWeights.z,
        metadataCorners.fineBilinearWeights.w,
    };

    float3 fineAlbedoRgb = float3(0.0, 0.0, 0.0);
    float fineRoughness = 0.0;
    float fineHardness = 0.0;
    float fineBrittleness = 0.0;
    float fineBandPhase = 0.0;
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
        fineAlbedoRgb += cornerSample.linearAlbedoRgb * cornerWeight;
        fineRoughness += cornerSample.roughness * cornerWeight;
        fineHardness += cornerSample.hardness * cornerWeight;
        fineBrittleness += cornerSample.brittleness * cornerWeight;
        fineBandPhase += cornerSample.stratigraphicBandPhase * cornerWeight;
    }

    StratigraphicHorizonSample blended = centerSample;
    blended.linearAlbedoRgb = fineAlbedoRgb;
    blended.roughness = fineRoughness;
    blended.hardness = fineHardness;
    blended.brittleness = fineBrittleness;
    blended.stratigraphicBandPhase = fineBandPhase;

    if (metadataCorners.coarseRingBlendWeight > 1.0e-4) {
        const uint coarseStratigraphyIndex = (metadataCorners.coarsePackedMetadata >> 10u) & 0x3FFu;
        const StratigraphicHorizonSample coarseSample =
            coarseStratigraphyIndex == centerStratigraphyIndex
                ? centerSample
                : evaluateStratigraphicHorizons3D(stratigraphyRecords, coarseStratigraphyIndex, columnContext, recipe,
                                                  stratigraphicDepthMeters, filterWidthMeters, true);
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
