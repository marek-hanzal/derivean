// Smooth 4-corner bilinear and cross-ring stratigraphic horizon optical blender eliminating nearest-neighbor block
// transitions when ColumnContextClipmap corners reference distinct conserved stratigraphy profiles.
#pragma once

#include "sparse-sdf/SparseSdfClipmapSampling.slang"
#include "sparse-sdf/VolumeStackCornerRecipeBlend.slang"
#include "sparse-sdf/VolumeStackHorizons.slang"
#include "visibility-buffer/VisibilityBarycentricCommon.slang"

struct ColumnContextMetadataCorners {
    uint4 finePackedMetadata;
    float4 fineBilinearWeights;
    uint4 coarsePackedMetadata;
    float4 coarseBilinearWeights;
    float coarseRingBlendWeight;
    bool hasStratigraphyMismatch;
    bool hasRecipeMismatch;
};

// Slim field-by-field clipmap ring blender (~20 peak regs vs 176 regs!): avoids materializing 4 full 176 B structs
// simultaneously and skips unused fluid wave/velocity/optics fields on Band A & Band B terrain resolves.
GpuColumnContextCell sampleClipmapRingCellAndPackedMetadata(
    ColumnContextClipmapBuffer clipmapBuffer, SparseSdfToroidalCornerQuery ringCorners,
    out uint4 packedMetadataCornersOut, out float4 bilinearWeightsOut) {
    packedMetadataCornersOut = uint4(
        loadColumnPackedMetadataFromBuffer(clipmapBuffer, ringCorners.index00),
        loadColumnPackedMetadataFromBuffer(clipmapBuffer, ringCorners.index10),
        loadColumnPackedMetadataFromBuffer(clipmapBuffer, ringCorners.index01),
        loadColumnPackedMetadataFromBuffer(clipmapBuffer, ringCorners.index11));
    const float fractionX = ringCorners.bilinearFraction.x;
    const float fractionY = ringCorners.bilinearFraction.y;
    bilinearWeightsOut = float4((1.0 - fractionX) * (1.0 - fractionY), fractionX * (1.0 - fractionY),
                                (1.0 - fractionX) * fractionY, fractionX * fractionY);

    GpuColumnContextCell cell = (GpuColumnContextCell)0;
    cell.elevationAndWater = blendColumnFloat4Field(clipmapBuffer, ringCorners, 0u);
    cell.axesChartVectors = blendColumnFloat4Field(clipmapBuffer, ringCorners, 16u);
    cell.tectonicAndClimate = blendColumnFloat4Field(clipmapBuffer, ringCorners, 32u);
    cell.surficialThicknesses = blendColumnFloat4Field(clipmapBuffer, ringCorners, 48u);
    cell.macroCoupling = blendColumnFloat4Field(clipmapBuffer, ringCorners, 64u);
    cell.gatesAndExposure = blendColumnFloat4Field(clipmapBuffer, ringCorners, 80u);
    cell.fallbackOptics = blendColumnFloat4Field(clipmapBuffer, ringCorners, 96u);
    const float4 fluidAuxiliary = blendColumnFloat4Field(clipmapBuffer, ringCorners, 144u);
    cell.fluidWetness = fluidAuxiliary.x;
    cell.waterDepthMeters = fluidAuxiliary.y;
    cell.strataPhasePrimary = fluidAuxiliary.z;
    cell.packedMetadata =
        (fractionY >= 0.5) ? ((fractionX >= 0.5) ? packedMetadataCornersOut.w : packedMetadataCornersOut.z)
                           : ((fractionX >= 0.5) ? packedMetadataCornersOut.y : packedMetadataCornersOut.x);
    return cell;
}

bool hasRecipeIndexMismatch(uint referenceRecipeIndex, uint4 packedMetadataCorners) {
    return (packedMetadataCorners.x & 0x3FFu) != referenceRecipeIndex ||
           (packedMetadataCorners.y & 0x3FFu) != referenceRecipeIndex ||
           (packedMetadataCorners.z & 0x3FFu) != referenceRecipeIndex ||
           (packedMetadataCorners.w & 0x3FFu) != referenceRecipeIndex;
}

bool hasStratigraphyIndexMismatch(uint referenceStratigraphyIndex, uint4 packedMetadataCorners) {
    return ((packedMetadataCorners.x >> 10u) & 0x3FFu) != referenceStratigraphyIndex ||
           ((packedMetadataCorners.y >> 10u) & 0x3FFu) != referenceStratigraphyIndex ||
           ((packedMetadataCorners.z >> 10u) & 0x3FFu) != referenceStratigraphyIndex ||
           ((packedMetadataCorners.w >> 10u) & 0x3FFu) != referenceStratigraphyIndex;
}

float evaluateFourCornerColumnFlagWeight(uint4 packedMetadataCorners, float4 bilinearWeights, uint flagBitMask) {
    const float4 cornerFlags = float4(
        (((packedMetadataCorners.x >> 24u) & flagBitMask) != 0u) ? 1.0 : 0.0,
        (((packedMetadataCorners.y >> 24u) & flagBitMask) != 0u) ? 1.0 : 0.0,
        (((packedMetadataCorners.z >> 24u) & flagBitMask) != 0u) ? 1.0 : 0.0,
        (((packedMetadataCorners.w >> 24u) & flagBitMask) != 0u) ? 1.0 : 0.0);
    return saturate(dot(cornerFlags, bilinearWeights));
}

// Evaluates continuous bilinear + cross-ring coverage in [0, 1] for any packedMetadata column flag bit,
// eliminating nearest-neighbor 0.5 m grid squares at fluid shorelines and shallow submerged beds.
float evaluateBilinearColumnFlagWeight(ColumnContextMetadataCorners metadataCorners, uint flagBitMask) {
    const float fineWeight =
        evaluateFourCornerColumnFlagWeight(metadataCorners.finePackedMetadata, metadataCorners.fineBilinearWeights,
                                           flagBitMask);
    if (metadataCorners.coarseRingBlendWeight <= 1.0e-4) {
        return fineWeight;
    }
    const float coarseWeight =
        evaluateFourCornerColumnFlagWeight(metadataCorners.coarsePackedMetadata, metadataCorners.coarseBilinearWeights,
                                           flagBitMask);
    return lerp(fineWeight, coarseWeight, saturate(metadataCorners.coarseRingBlendWeight));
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

    const uint referenceRecipeIndex = metadataCornersOut.finePackedMetadata.x & 0x3FFu;
    const uint referenceStratigraphyIndex = (metadataCornersOut.finePackedMetadata.x >> 10u) & 0x3FFu;
    bool recipeMismatch = hasRecipeIndexMismatch(referenceRecipeIndex, metadataCornersOut.finePackedMetadata);
    bool mismatch = hasStratigraphyIndexMismatch(referenceStratigraphyIndex, metadataCornersOut.finePackedMetadata);

    if (corners.coarseRingBlendWeight > 1.0e-4) {
        const SparseSdfToroidalCornerQuery coarseCorners =
            resolveToroidalClipmapCornersForExactRing(grid, chartXZ, corners.ringIndex + 1u);
        const GpuColumnContextCell coarseCell = sampleClipmapRingCellAndPackedMetadata(
            clipmapBuffer, coarseCorners, metadataCornersOut.coarsePackedMetadata,
            metadataCornersOut.coarseBilinearWeights);
        const float coarseWeight = saturate(corners.coarseRingBlendWeight);
        metadataCornersOut.coarseRingBlendWeight = coarseWeight;
        recipeMismatch = recipeMismatch ||
                         hasRecipeIndexMismatch(referenceRecipeIndex, metadataCornersOut.coarsePackedMetadata);
        mismatch = mismatch ||
                   hasStratigraphyIndexMismatch(referenceStratigraphyIndex, metadataCornersOut.coarsePackedMetadata);
        fineCell = lerpColumnContextCells(fineCell, coarseCell, coarseWeight);
    }
    metadataCornersOut.hasRecipeMismatch = recipeMismatch;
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
    const uint centerRecipeIndex = packedMetadata & 0x3FFu;
    recipeOut = loadGeologicalStackRecipeFromBuffer(stackRecipes, centerRecipeIndex);
    if (metadataCornersOut.hasRecipeMismatch) {
        blendRecipeMantleFieldsAcrossCorners(
            stackRecipes, metadataCornersOut.finePackedMetadata, metadataCornersOut.fineBilinearWeights,
            metadataCornersOut.coarsePackedMetadata, metadataCornersOut.coarseBilinearWeights,
            metadataCornersOut.coarseRingBlendWeight, centerRecipeIndex, recipeOut);
    }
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
    uint cornerPrimaryClasses[4] = {
        centerSample.primaryMatterClass,
        centerSample.primaryMatterClass,
        centerSample.primaryMatterClass,
        centerSample.primaryMatterClass,
    };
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
        cornerPrimaryClasses[cornerIndex] = cornerSample.primaryMatterClass;
    }

    uint dominantClass = centerSample.primaryMatterClass;
    float dominantWeight = 0.0;
    uint runnerUpClass = centerSample.secondaryMatterClass;
    float runnerUpWeight = 0.0;
    resolveFourCornerTopTwoMatterClasses(cornerPrimaryClasses, cornerWeights, dominantClass, dominantWeight,
                                         runnerUpClass, runnerUpWeight);

    StratigraphicHorizonSample blended = centerSample;
    blended.linearAlbedoRgb = blendedAlbedoRgb;
    blended.roughness = blendedRoughness;
    blended.hardness = blendedHardness;
    blended.brittleness = blendedBrittleness;
    blended.stratigraphicBandPhase = blendedBandPhase;
    if (dominantWeight > 1.0e-4) {
        blended.primaryMatterClass = dominantClass;
        if (runnerUpWeight > 0.01 && runnerUpClass != dominantClass) {
            blended.secondaryMatterClass = runnerUpClass;
            blended.secondaryMatterBlend =
                saturate(runnerUpWeight / max(dominantWeight + runnerUpWeight, 1.0e-4));
        }
    }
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
