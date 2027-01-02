// Cohesive unified data-driven surficial mantle optical projection (264 lines): evaluates 5-bit matter class
// transitions, slope-aware soil/talus/cryosphere shedding, organic cliff stripping, and Lekner & Dorf (1988) capillary
// wetness using uniform SurfaceMatterOpticalRow lookups.
#pragma once

#include "sparse-sdf/VolumeStackErosion.slang"
#include "sparse-sdf/VolumeStackFracture.slang"
#include "surface-matter/SurfaceMatterClassTable.slang"

struct SurficialMantleResult {
    float signedDistanceMeters;
    float3 linearAlbedoRgb;
    float roughness;
    float wetness;
    float snowIceCover;
    uint primaryMatterClass;
    uint secondaryMatterClass;
    float secondaryMatterBlend;
};

// Propagates continuous surficial overlay coverage (0.05..1.0) into primary/secondary matter classes so deferred
// Height-Blend fills joints and crevices at low overlay coverage and protrudes sharp rock ridges at high coverage.
void applySurficialOverlayMatterClassTransition(float overlayWeight, uint overlayMatterClass,
                                                inout uint primaryClassInOut, inout uint secondaryClassInOut,
                                                inout float secondaryBlendInOut) {
    const float clampedWeight = saturate(overlayWeight);
    if (clampedWeight <= 0.05) {
        return;
    }
    if (clampedWeight >= 0.50) {
        if (overlayMatterClass != primaryClassInOut) {
            secondaryClassInOut = primaryClassInOut;
            primaryClassInOut = overlayMatterClass;
        }
        secondaryBlendInOut = 1.0 - clampedWeight;
    } else if (overlayMatterClass != primaryClassInOut) {
        secondaryClassInOut = overlayMatterClass;
        secondaryBlendInOut = clampedWeight;
    }
}

// Exact 3-class top-2 transition between underlying primary class (1 - totalOverlay) and a split two-component overlay.
void applyDualSurficialOverlayMatterClassTransition(float firstOverlayWeight, uint firstOverlayClass,
                                                    float secondOverlayWeight, uint secondOverlayClass,
                                                    inout uint primaryClassInOut, inout uint secondaryClassInOut,
                                                    inout float secondaryBlendInOut) {
    const float firstWeight = max(firstOverlayWeight, 0.0);
    const float secondWeight = max(secondOverlayWeight, 0.0);
    const float rawOverlaySum = firstWeight + secondWeight;
    const float totalOverlayWeight = saturate(rawOverlaySum);
    if (totalOverlayWeight <= 0.05) {
        return;
    }
    const float scale = (rawOverlaySum > 1.0) ? (1.0 / rawOverlaySum) : 1.0;
    uint candidateClasses[3] = {primaryClassInOut, firstOverlayClass, secondOverlayClass};
    float candidateWeights[3] = {max(1.0 - totalOverlayWeight, 0.0), firstWeight * scale, secondWeight * scale};
    if (candidateClasses[1] == candidateClasses[0]) {
        candidateWeights[0] += candidateWeights[1];
        candidateWeights[1] = 0.0;
    }
    if (candidateClasses[2] == candidateClasses[0]) {
        candidateWeights[0] += candidateWeights[2];
        candidateWeights[2] = 0.0;
    } else if (candidateClasses[2] == candidateClasses[1]) {
        candidateWeights[1] += candidateWeights[2];
        candidateWeights[2] = 0.0;
    }
    uint topOneClass = candidateClasses[0];
    float topOneWeight = candidateWeights[0];
    uint topTwoClass = candidateClasses[0];
    float topTwoWeight = 0.0;
    [unroll]
    for (uint slotIndex = 1u; slotIndex < 3u; ++slotIndex) {
        const float slotWeight = candidateWeights[slotIndex];
        if (slotWeight > topOneWeight) {
            topTwoClass = topOneClass;
            topTwoWeight = topOneWeight;
            topOneClass = candidateClasses[slotIndex];
            topOneWeight = slotWeight;
        } else if (slotWeight > topTwoWeight) {
            topTwoClass = candidateClasses[slotIndex];
            topTwoWeight = slotWeight;
        }
    }
    primaryClassInOut = topOneClass;
    secondaryClassInOut = (topTwoWeight > 1.0e-4 && topTwoClass != topOneClass) ? topTwoClass : secondaryClassInOut;
    secondaryBlendInOut = (topTwoWeight > 1.0e-4 && topTwoClass != topOneClass)
                              ? saturate(topTwoWeight / max(topOneWeight + topTwoWeight, 1.0e-5))
                              : 0.0;
}

bool isColumnSurfaceFluidFrozen(uint columnFlags, uint packedFluidChannels) {
    const float4 fluidChannels = unpackFluidChannelsUnorm8x4(packedFluidChannels);
    return ((columnFlags & sparseSdfColumnFlagConsolidatedSeaIce) != 0u) ||
           (fluidChannels.y > 0.5 && fluidChannels.y >= 0.85 * max(fluidChannels.w, 1.0e-3));
}

// Lekner & Dorf (1988) physically based internal-reflection wet rock darkening (docs/credits.md).
float3 evaluateWetSurfaceAlbedoRgb(float3 dryAlbedoRgb, float wetnessFraction) {
    const float clampedWetness = saturate(wetnessFraction);
    if (clampedWetness <= 1.0e-4) {
        return dryAlbedoRgb;
    }
    const float3 darkened = dryAlbedoRgb * lerp(float3(0.42, 0.40, 0.38), float3(0.72, 0.70, 0.68), dryAlbedoRgb);
    return lerp(dryAlbedoRgb, darkened, clampedWetness);
}

void projectSurficialMantleOptics(float3 chartPointMeters, GpuColumnContextCell columnContext,
                                  StratigraphicHorizonSample horizonSample, DifferentialErosionResult erosionResult,
                                  FractureBreakupResult fractureResult, float3 surfaceNormalChartUnit,
                                  float continuousWaterFlagWeight, float talusWeightIn, float soilWeightIn,
                                  float glacialIceWeight, float snowWeightIn, inout SurficialMantleResult resultInOut) {
    const float stackWeight = saturate(columnContext.gatesAndExposure.z);
    const float slopeGradient = max(columnContext.elevationAndWater.w, 0.0);
    const float fluidMask = saturate(columnContext.macroCoupling.x);
    const float crevasseStrain = saturate(columnContext.macroCoupling.w);

    const float surfaceUpwardCosine = saturate(surfaceNormalChartUnit.y);
    const float trueSurfaceSlopeTangent =
        surfaceUpwardCosine > 0.08
            ? (sqrt(max(1.0 - surfaceUpwardCosine * surfaceUpwardCosine, 0.0)) / surfaceUpwardCosine)
            : 12.0;
    const float opticalSlopeGradient = max(slopeGradient, trueSurfaceSlopeTangent);
    const float cliffWallSoilRetention = 1.0 - smoothstep(0.38, 0.78, trueSurfaceSlopeTangent);
    const float exposedBlockCapAllowance = smoothstep(0.84, 0.97, surfaceUpwardCosine) * 0.22;
    const float exposedBlockWallSuppression =
        1.0 - saturate(fractureResult.exposedBlockRockMask) * (0.98 - exposedBlockCapAllowance);
    const float soilWeight = soilWeightIn * cliffWallSoilRetention * exposedBlockWallSuppression;
    const float talusWeight = talusWeightIn * (1.0 - smoothstep(0.88, 1.55, trueSurfaceSlopeTangent)) *
                              (1.0 - 0.92 * saturate(fractureResult.exposedBlockRockMask));
    const float snowWeight = snowWeightIn * (1.0 - smoothstep(0.76, 1.48, trueSurfaceSlopeTangent));

    const uint fallbackMatterClass = unpackColumnFallbackMatterClass(columnContext.packedMetadata);
    const SurfaceMatterOpticalRow fallbackMatterRow = lookupSurfaceMatterOpticalRow(fallbackMatterClass);
    // Unconsolidated organic humus/turf fallback cover from adjacent valley-floor cells cannot cling to sheer bedrock
    // cliff faces; shed it smoothly into the underlying stratigraphic bedrock horizon above repose slope!
    const float organicFallbackCliffShed =
        (1.0 - cliffWallSoilRetention) * smoothstep(0.05, 0.15, fallbackMatterRow.organicCoverAffinity);
    const float effectiveStackWeight = lerp(stackWeight, 1.0, organicFallbackCliffShed);

    float3 albedo = lerp(columnContext.fallbackOptics.xyz, horizonSample.linearAlbedoRgb, effectiveStackWeight);
    float roughness = lerp(columnContext.fallbackOptics.w, horizonSample.roughness, effectiveStackWeight);
    uint primaryClass = effectiveStackWeight >= 0.50 ? horizonSample.primaryMatterClass : fallbackMatterClass;
    uint secondaryClass =
        effectiveStackWeight >= 0.50 ? horizonSample.secondaryMatterClass : horizonSample.primaryMatterClass;
    float secondaryBlend = effectiveStackWeight >= 0.50 ? horizonSample.secondaryMatterBlend : 0.0;
    if (effectiveStackWeight > 0.05 && effectiveStackWeight < 0.95 &&
        fallbackMatterClass != horizonSample.primaryMatterClass) {
        if (effectiveStackWeight >= 0.50) {
            if ((1.0 - effectiveStackWeight) > secondaryBlend) {
                secondaryClass = fallbackMatterClass;
                secondaryBlend = 1.0 - effectiveStackWeight;
            }
        } else {
            secondaryClass = horizonSample.primaryMatterClass;
            secondaryBlend = effectiveStackWeight;
        }
    }
    const SurfaceMatterOpticalRow baseMatterRow = lookupSurfaceMatterOpticalRow(primaryClass);
    if (effectiveStackWeight <= 0.35 && baseMatterRow.cryosphereCoverFlag > 0.5) {
        resultInOut.snowIceCover = 1.0;
    }

    const float creviceShade = lerp(1.0, 0.86, saturate(fractureResult.fractureProximity * 0.70 +
                                                        erosionResult.undercutRecessWeight * 0.30));
    const float3 mineralTintRgb = lerp(float3(0.92, 0.96, 1.06), float3(1.08, 1.03, 0.93),
                                       saturate(0.5 + 0.5 * fractureResult.blockMineralTintBias));
    albedo *= creviceShade * mineralTintRgb * clamp(fractureResult.blockAlbedoModulation, 0.78, 1.55);
    const float blockRoughnessFloor = roughness >= 0.78 ? 0.78 : 0.25;
    roughness =
        lerp(roughness, max(roughness - 0.03, blockRoughnessFloor), saturate(fractureResult.exposedBlockRockMask * 0.50));

    if (talusWeight > 0.05) {
        const SurfaceMatterOpticalRow talusRow = lookupSurfaceMatterOpticalRow(surfaceMatterClassTalusScree);
        const float3 screeAlbedo = lerp(albedo * 0.88, talusRow.primaryLinearAlbedoRgb, 0.35);
        albedo = lerp(albedo, screeAlbedo, talusWeight);
        roughness = lerp(roughness, talusRow.primaryRoughness, talusWeight);
        applySurficialOverlayMatterClassTransition(
            talusWeight, surfaceMatterClassTalusScree, primaryClass, secondaryClass, secondaryBlend);
    }
    if (soilWeight > 0.05) {
        const float vegetationSlopeRetention = 1.0 - smoothstep(0.32, 0.68, opticalSlopeGradient);
        const float vegetationCover = saturate(columnContext.surficialThicknesses.z) * vegetationSlopeRetention;
        const float wetOrganicDepressionWeight =
            smoothstep(0.45, 0.80, max(saturate(columnContext.surficialThicknesses.w), saturate(columnContext.fluidWetness))) *
            smoothstep(0.28, 0.65, vegetationCover) * (1.0 - smoothstep(0.08, 0.22, opticalSlopeGradient));
        const uint soilBaseClass =
            wetOrganicDepressionWeight > 0.45 ? surfaceMatterClassPeatHumus : surfaceMatterClassSoilClayLoam;
        const SurfaceMatterOpticalRow soilRow = lookupSurfaceMatterOpticalRow(soilBaseClass);
        const SurfaceMatterOpticalRow turfRow = lookupSurfaceMatterOpticalRow(surfaceMatterClassOrganicTurfMoss);
        const float3 mantleAlbedo =
            lerp(soilRow.primaryLinearAlbedoRgb, turfRow.primaryLinearAlbedoRgb, vegetationCover * 0.85);
        albedo = lerp(albedo, mantleAlbedo, soilWeight);
        roughness = lerp(roughness, lerp(soilRow.primaryRoughness, turfRow.primaryRoughness, vegetationCover),
                         soilWeight);
        const float turfFraction =
            smoothstep(0.24, 0.72, vegetationCover) * (1.0 - smoothstep(0.35, 0.70, wetOrganicDepressionWeight));
        applyDualSurficialOverlayMatterClassTransition(soilWeight * (1.0 - turfFraction), soilBaseClass,
                                                       soilWeight * turfFraction, surfaceMatterClassOrganicTurfMoss,
                                                       primaryClass, secondaryClass, secondaryBlend);
    }
    if (glacialIceWeight > 0.05) {
        const SurfaceMatterOpticalRow glacialRow = lookupSurfaceMatterOpticalRow(surfaceMatterClassGlacialBlueIce);
        const float crevasseBlue = saturate(crevasseStrain * 0.85 + fractureResult.fractureProximity * 0.45);
        const float3 glacialAlbedo =
            lerp(glacialRow.primaryLinearAlbedoRgb, glacialRow.secondaryLinearAlbedoRgb, crevasseBlue);
        albedo = lerp(albedo, glacialAlbedo, glacialIceWeight);
        roughness =
            lerp(roughness, lerp(glacialRow.primaryRoughness, glacialRow.secondaryRoughness, crevasseBlue),
                 glacialIceWeight);
        resultInOut.snowIceCover = max(resultInOut.snowIceCover, glacialIceWeight);
        applySurficialOverlayMatterClassTransition(
            glacialIceWeight, surfaceMatterClassGlacialBlueIce, primaryClass, secondaryClass, secondaryBlend);
    }
    if (snowWeight > 0.05) {
        const SurfaceMatterOpticalRow snowRow = lookupSurfaceMatterOpticalRow(surfaceMatterClassSnowFirn);
        albedo = lerp(albedo, snowRow.primaryLinearAlbedoRgb, snowWeight);
        roughness = lerp(roughness, snowRow.primaryRoughness, snowWeight);
        resultInOut.snowIceCover = max(resultInOut.snowIceCover, snowWeight);
        applySurficialOverlayMatterClassTransition(
            snowWeight, surfaceMatterClassSnowFirn, primaryClass, secondaryClass, secondaryBlend);
    }

    const uint columnFlags = (columnContext.packedMetadata >> 24u) & sparseSdfColumnFlagsBitMask;
    const bool moltenSurfacePlate = (columnFlags & sparseSdfColumnFlagMoltenPlate) != 0u;
    const bool consolidatedSurfaceIce = isColumnSurfaceFluidFrozen(columnFlags, columnContext.packedFluidChannels);
    const float discreteWaterFlag = ((columnFlags & sparseSdfColumnFlagHasWater) != 0u) ? 1.0 : 0.0;
    const float waterCoverageWeight =
        max(continuousWaterFlagWeight >= 0.0 ? saturate(continuousWaterFlagWeight) : discreteWaterFlag,
            smoothstep(0.01, 0.14, max(columnContext.waterDepthMeters, fluidMask * 0.20)));
    float capillaryWetness = 0.0;
    if (waterCoverageWeight > 1.0e-3 && !moltenSurfacePlate && !consolidatedSurfaceIce &&
        resultInOut.snowIceCover < 0.65) {
        const float heightAboveWater = max(chartPointMeters.y - columnContext.elevationAndWater.z, 0.0);
        capillaryWetness = saturate(1.0 - heightAboveWater / 6.0) * smoothstep(0.0, 1.0, waterCoverageWeight);
    }
    const float resolvedOrganicVelvet = lookupSurfaceMatterOpticalRow(primaryClass).organicCoverAffinity;
    // Subsurface humus moisture (surficialThicknesses.w <= 0.36) applies strictly to soil-mantled turf/loam and
    // never turns dry exposed bedrock, protruding megablocks, or steep canyon walls into glossy wet plastic; active
    // rainfall (> 0.40), active liquid fluid, and shoreline capillary rise remain unobstructed on all surfaces.
    const float passiveSoilMoisture = min(saturate(columnContext.surficialThicknesses.w), 0.36) * saturate(soilWeight);
    const float activePrecipitationWetness =
        smoothstep(0.38, 0.55, saturate(columnContext.surficialThicknesses.w)) * saturate(columnContext.surficialThicknesses.w);
    const float steepDryRockMask =
        smoothstep(0.28, 0.58, trueSurfaceSlopeTangent) * (1.0 - saturate(soilWeight * 1.4));
    const float localFluidSurfaceWetness = saturate(columnContext.fluidWetness) * (1.0 - 0.65 * steepDryRockMask);
    const float effectiveSurfaceWetness =
        max(max(passiveSoilMoisture, activePrecipitationWetness), localFluidSurfaceWetness);
    const float totalWetness = saturate(max(effectiveSurfaceWetness, capillaryWetness));
    const float nonOrganicGlossEligibility = (1.0 - saturate(resolvedOrganicVelvet * 1.8)) * (1.0 - resultInOut.snowIceCover);
    const float saturatedFilm =
        smoothstep(0.56, 0.94, max(capillaryWetness, max(activePrecipitationWetness, localFluidSurfaceWetness) *
                                                         (1.0 - saturate(soilWeight * 0.65)))) *
        nonOrganicGlossEligibility;
    albedo = evaluateWetSurfaceAlbedoRgb(albedo, totalWetness * (1.0 - resultInOut.snowIceCover * 0.85));
    roughness = lerp(roughness, min(roughness, 0.34), saturatedFilm * 0.42);

    resultInOut.linearAlbedoRgb = clamp(albedo, float3(0.008, 0.008, 0.008), float3(0.95, 0.95, 0.95));
    resultInOut.roughness = saturate(roughness);
    resultInOut.wetness = totalWetness;
    resultInOut.primaryMatterClass = primaryClass;
    resultInOut.secondaryMatterClass = secondaryClass;
    resultInOut.secondaryMatterBlend = saturate(secondaryBlend);
}
