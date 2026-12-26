// Multi-scale melt-crust thermal, rift, foundering, and Wien photometric mean field evaluator matching CPU
// EvaluateMagmaOceanCrust.cpp & EvaluateMagmaCrustVoronoi.hpp across all 4 cascade scales (0..3).
#pragma once

#include "planet-surface/SurfaceMagmaCrustVoronoi.slang"

struct GpuMagmaCrustFieldSample {
    float surfaceTemperatureKelvin;
    float incandescentRiftKelvin;
    float crustFloorKelvin;
    float exposedMagmaFraction;
    float combinedRiftFactor;
    float combinedFounderingFraction;
    float combinedSlabAgeUnit;
    float dominantEdgeDistanceMeters;
    float dominantRiftHalfWidthMeters;
    float dominantCellSizeMeters;
    float3 dominantFissureWallDirectionWorldUnit;
    float surfaceRoughnessSignal;
    float detailVisibility;
    float meltoutFraction;
};

float computeGpuMagmaPhotometricMeanKelvin(float crustSkinKelvin, float incandescentRiftKelvin, float exposedArea) {
    const float wienConstantKelvin = 26000.0;
    const float safeRift = max(incandescentRiftKelvin, 1.0);
    const float safeCrust = clamp(crustSkinKelvin, 1.0, safeRift);
    const float clampedExposed = saturate(exposedArea);
    if (clampedExposed >= 1.0 - 1.0e-6 || safeCrust >= safeRift - 1.0e-4) return safeRift;
    if (clampedExposed <= 1.0e-6) return safeCrust;
    const float relativeCrust = exp(max(wienConstantKelvin * (1.0 / safeRift - 1.0 / safeCrust), -60.0));
    const float effectiveArea = clamp(clampedExposed + (1.0 - clampedExposed) * relativeCrust, 1.0e-12, 1.0);
    const float denominator = 1.0 - (safeRift * log(effectiveArea)) / wienConstantKelvin;
    return denominator > 1.0e-5 ? clamp(safeRift / denominator, safeCrust, safeRift) : safeCrust;
}

float computeGpuMagmaScaleVisibility(float cellSizeMeters, float minimumVisibleFilterMeters, float visibilityFootprint) {
    const float fadeIn = minimumVisibleFilterMeters > 0.0
        ? smoothstep(0.5 * minimumVisibleFilterMeters, 1.8 * minimumVisibleFilterMeters, visibilityFootprint)
        : 1.0;
    const float fadeOut = 1.0 - smoothstep(0.15 * cellSizeMeters, 0.45 * cellSizeMeters, visibilityFootprint);
    return fadeIn * fadeOut;
}

// Matches CPU detail::computeResolvedScaleRift (EvaluateMagmaCrustVoronoi.hpp) transition constants (0.24 / 0.72).
float computeGpuResolvedMagmaRift(float edgeDistanceMeters, float riftHalfWidth, float edgeFilterWidthMeters) {
    const float transitionMeters = max(0.24 * riftHalfWidth, 0.72 * edgeFilterWidthMeters);
    const float outerEdge = riftHalfWidth + transitionMeters;
    if (edgeDistanceMeters >= outerEdge) return 0.0;
    const float rawRift = 1.0 - smoothstep(max(0.0, riftHalfWidth - 0.25 * transitionMeters), outerEdge, edgeDistanceMeters);
    const float widthConservation = min(1.0, (2.4 * riftHalfWidth) / max(2.4 * riftHalfWidth, edgeFilterWidthMeters));
    const float clampedRaw = saturate(rawRift);
    const float shapedRift = (clampedRaw > 0.0 && clampedRaw < 1.0) ? pow(clampedRaw, 0.80) : clampedRaw;
    return shapedRift * (0.68 + 0.32 * widthConservation);
}

GpuMagmaCrustFieldSample evaluateGpuMagmaCrustField(
    MagmaCrustShaderUniforms magmaUniforms, float3 deltaWorldMeters, float3 chartEastWorld, float3 chartUpWorld,
    float3 chartSouthWorld, float3 materialDerivativeX, float3 materialDerivativeY, float bulkTemperatureKelvin,
    float visibilityFootprintMeters, float eyeDistanceMeters
) {
    GpuMagmaCrustFieldSample result = (GpuMagmaCrustFieldSample)0;
    const float solidusKelvin = magmaUniforms.stateParameters.z;
    const float liquidusKelvin = magmaUniforms.stateParameters.w;
    const float elapsedSeconds = magmaUniforms.stateParameters.y;
    const float superheatFraction = saturate((bulkTemperatureKelvin - solidusKelvin) / max(1.0, liquidusKelvin - solidusKelvin));
    const float meltoutStartKelvin = magmaUniforms.meltoutBoundsKelvinAndReserved.x;
    const float meltoutCompleteKelvin = max(meltoutStartKelvin + 1.0, magmaUniforms.meltoutBoundsKelvinAndReserved.y);
    const float meltoutFraction = smoothstep(meltoutStartKelvin, meltoutCompleteKelvin, bulkTemperatureKelvin);
    const float baseExposedArea = clamp(0.11 + 0.11 * superheatFraction, 0.05, 0.25);
    const float exposedArea = baseExposedArea + meltoutFraction * (1.0 - baseExposedArea);
    const float incandescentRiftKelvin = bulkTemperatureKelvin * (0.95 + 0.05 * superheatFraction);
    const float baseFloorKelvin = min(solidusKelvin * (0.436 + 0.100 * superheatFraction), incandescentRiftKelvin);
    const float baseCeilingKelvin = min(solidusKelvin * (0.650 + 0.150 * superheatFraction), incandescentRiftKelvin);
    const float floorKelvin = lerp(baseFloorKelvin, incandescentRiftKelvin, meltoutFraction);
    const float ceilingKelvin = lerp(baseCeilingKelvin, incandescentRiftKelvin, meltoutFraction);
    const float meanAgeUnit = 0.72 - 0.14 * superheatFraction;
    const float meanCrustSkinKelvin = ceilingKelvin - meanAgeUnit * (ceilingKelvin - floorKelvin);
    const float photometricMeanKelvin =
        computeGpuMagmaPhotometricMeanKelvin(meanCrustSkinKelvin, incandescentRiftKelvin, exposedArea);

    result.incandescentRiftKelvin = incandescentRiftKelvin;
    result.crustFloorKelvin = floorKelvin;
    result.meltoutFraction = meltoutFraction;
    result.dominantEdgeDistanceMeters = 100.0;
    result.dominantRiftHalfWidthMeters = 0.5;
    result.dominantCellSizeMeters = 25.0;
    result.dominantFissureWallDirectionWorldUnit = chartEastWorld;
    if (meltoutFraction >= 0.9999) {
        result.surfaceTemperatureKelvin = photometricMeanKelvin;
        result.exposedMagmaFraction = exposedArea;
        result.combinedRiftFactor = 1.0;
        result.detailVisibility = 1.0;
        return result;
    }

    // Distance-coupled effective footprint guarantees smooth C1 scale handoff across all altitudes (zero hard rings).
    const float effectiveVisibilityFootprint = max(visibilityFootprintMeters, eyeDistanceMeters * 0.0048);
    float visibilitySum = 0.0, combinedRift = 0.0, weightedFoundering = 0.0, weightedAge = 0.0, attributeWeightSum = 0.0;
    float weightedRoughness = 0.0, bestEdgeScore = 1.0e9;

    [unroll]
    for (int scaleIndex = 0; scaleIndex < 4; ++scaleIndex) {
        const MagmaCrustScaleOriginUniforms scale = magmaUniforms.scales[scaleIndex];
        const float cellSizeMeters = scale.baseFractionAndCellSizeMeters.w;
        const float detailVisibility =
            computeGpuMagmaScaleVisibility(cellSizeMeters, scale.scaleDescriptorParameters.w, effectiveVisibilityFootprint);
        if (detailVisibility <= 1.0e-4) continue;

        const GpuMagmaVoronoiPlateHit hit = evaluateGpuMagmaVoronoiPlate3d(deltaWorldMeters, scale);
        const float riftHalfWidth = scale.scaleDescriptorParameters.x * (0.86 + 0.44 * superheatFraction) * hit.widthModulation;
        const float3 wallChart = float3(dot(hit.fissureWallDirectionWorldUnit, chartEastWorld),
                                        dot(hit.fissureWallDirectionWorldUnit, chartUpWorld),
                                        dot(hit.fissureWallDirectionWorldUnit, chartSouthWorld));
        const float2 wallHorizontal = wallChart.xz;
        const float wallHorizontalLength = length(wallHorizontal);
        const float2 wallHorizontalDirectionUnit =
            wallHorizontalLength > 1.0e-4 ? (wallHorizontal / wallHorizontalLength) : float2(1.0, 0.0);
        const float anisotropicEdgeFootprint = clamp(
            max(abs(dot(materialDerivativeX.xz, wallHorizontalDirectionUnit)),
                abs(dot(materialDerivativeY.xz, wallHorizontalDirectionUnit))),
            0.008, 32.0);
        const float resolvedRift =
            computeGpuResolvedMagmaRift(hit.edgeDistanceMeters, riftHalfWidth, anisotropicEdgeFootprint);

        const float effectivePeriod =
            max(20.0, scale.scaleDescriptorParameters.y * hit.platePeriodJitter * (1.20 - 0.40 * superheatFraction));
        const float cycleTotal = hit.platePhaseUnit + elapsedSeconds / effectivePeriod;
        const float cycle = cycleTotal - floor(cycleTotal);
        const float founderingEnd = 0.07 + 0.06 * superheatFraction;
        const float founderingPulse =
            smoothstep(0.0, 0.025, cycle) * (1.0 - smoothstep(founderingEnd - 0.02, founderingEnd + 0.04, cycle));
        const float marginBias = 0.35 + 0.65 * (1.0 - smoothstep(0.05 * cellSizeMeters, 0.28 * cellSizeMeters, hit.edgeDistanceMeters));
        const float resolvedFoundering =
            saturate(max(founderingPulse * marginBias, smoothstep(0.93, 1.0, cycle) * 0.30 * marginBias));
        const float coolingProgress = saturate((cycle - founderingEnd) / max(0.1, 0.93 - founderingEnd));
        const float shapedCooling = (coolingProgress > 0.0 && coolingProgress < 1.0) ? pow(coolingProgress, 0.45) : coolingProgress;
        const float resolvedAge =
            saturate(shapedCooling * (1.0 - 0.85 * resolvedFoundering) + 0.14 * hit.plateThicknessBias + 0.08 * hit.surfaceRoughness);

        visibilitySum += detailVisibility;
        combinedRift = max(combinedRift, scale.combineWeightsAndReserved.x * detailVisibility * resolvedRift);
        const float attributeWeight = scale.combineWeightsAndReserved.y * detailVisibility;
        weightedFoundering += attributeWeight * (detailVisibility * resolvedFoundering);
        weightedAge += attributeWeight * (meanAgeUnit + detailVisibility * (resolvedAge - meanAgeUnit));
        weightedRoughness += attributeWeight * hit.surfaceRoughness;
        attributeWeightSum += attributeWeight;

        const float clearEdgeMeters = max(hit.edgeDistanceMeters - riftHalfWidth, 0.0) / max(detailVisibility, 0.25);
        if (detailVisibility > 0.05 && clearEdgeMeters < bestEdgeScore) {
            bestEdgeScore = clearEdgeMeters;
            result.dominantEdgeDistanceMeters = hit.edgeDistanceMeters;
            result.dominantRiftHalfWidthMeters = riftHalfWidth;
            result.dominantCellSizeMeters = cellSizeMeters;
            result.dominantFissureWallDirectionWorldUnit = hit.fissureWallDirectionWorldUnit;
        }
    }

    const float combinedFoundering = attributeWeightSum > 1.0e-5 ? saturate(weightedFoundering / attributeWeightSum) : 0.0;
    const float combinedAge = attributeWeightSum > 1.0e-5 ? saturate(weightedAge / attributeWeightSum) : meanAgeUnit;
    const float crustSkinKelvin = ceilingKelvin - combinedAge * (ceilingKelvin - floorKelvin);
    const float founderingTarget = lerp(bulkTemperatureKelvin * (0.86 + 0.09 * superheatFraction), incandescentRiftKelvin, meltoutFraction);
    const float founderingKelvin = crustSkinKelvin + combinedFoundering * max(0.0, founderingTarget - crustSkinKelvin);
    const float resolvedKelvin = founderingKelvin + saturate(combinedRift) * max(0.0, incandescentRiftKelvin - founderingKelvin);
    const float clampedVisibility = saturate(visibilitySum);
    result.surfaceTemperatureKelvin = lerp(photometricMeanKelvin, resolvedKelvin, clampedVisibility);
    const float localExposed = saturate(max(combinedRift, combinedFoundering));
    result.exposedMagmaFraction = saturate(lerp(lerp(exposedArea, localExposed, clampedVisibility), 1.0, meltoutFraction));
    result.combinedRiftFactor = saturate(combinedRift);
    result.combinedFounderingFraction = combinedFoundering;
    result.combinedSlabAgeUnit = combinedAge;
    result.surfaceRoughnessSignal = attributeWeightSum > 1.0e-5 ? (weightedRoughness / attributeWeightSum) : 0.0;
    result.detailVisibility = clampedVisibility;
    return result;
}
