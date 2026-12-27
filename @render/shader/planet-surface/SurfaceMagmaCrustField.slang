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
    float nearestFissureClearMeters;
    float riftCoreDepth;
    float3 rimNormalPerturbationWorld;
    float3 fissureFluxVectorWorld;
    float fissureTotalSolidAngle;
    float surfaceRoughnessSignal;
    float detailVisibility;
    float meltoutFraction;
};

// Accumulates C1-continuous recessed-fissure rim bevel and radiative solid-angle flux from one Voronoi edge so
// plate medial axes, corners, and scale overlaps never produce razor-sharp V-shaped specular discontinuities.
void accumulateFissureEdgeInfluence(
    float edgeDistanceMeters, float riftHalfWidthMeters, float scaleInfluenceWeight,
    float3 wallDirectionWorldUnit, inout float nearestClearMetersInOut, inout float3 rimPerturbationWorldInOut,
    inout float3 fluxVectorWorldInOut, inout float totalSolidAngleInOut
) {
    const float clearDistanceMeters = max(edgeDistanceMeters - riftHalfWidthMeters, 0.0);
    nearestClearMetersInOut = min(nearestClearMetersInOut, clearDistanceMeters);
    if (clearDistanceMeters >= 3.4) {
        return;
    }
    const float lipSteepBand = exp(-clearDistanceMeters * clearDistanceMeters / (0.16 * 0.16)) *
                               smoothstep(0.0, 0.05, clearDistanceMeters + 0.03);
    const float rimOuterRoll =
        smoothstep(0.20, 0.55, clearDistanceMeters) * (1.0 - smoothstep(0.70, 1.65, clearDistanceMeters));
    rimPerturbationWorldInOut += wallDirectionWorldUnit * ((1.15 * lipSteepBand - 0.28 * rimOuterRoll) * scaleInfluenceWeight);

    // Recessed magma rift sits ~0.20..0.48 m below the chilled basalt plate rim, so geometric radiative form factor
    // decays as inverse-square across the flat plate interior while lighting tilted fissure banks intensely.
    const float effectiveWidthMeters = max(2.0 * riftHalfWidthMeters, 0.30);
    const float effectiveRimHeightMeters = clamp(0.18 + 0.24 * riftHalfWidthMeters, 0.18, 0.52);
    const float stripAreaScale = effectiveWidthMeters * effectiveRimHeightMeters;
    const float offsetDistance = clearDistanceMeters + 0.22;
    const float edgeSolidAngle =
        (stripAreaScale / (offsetDistance * offsetDistance + stripAreaScale)) *
        (1.0 - smoothstep(0.95, 3.25, clearDistanceMeters)) * scaleInfluenceWeight;
    fluxVectorWorldInOut += wallDirectionWorldUnit * edgeSolidAngle;
    totalSolidAngleInOut += edgeSolidAngle;
}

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
    result.nearestFissureClearMeters = 100.0;
    result.riftCoreDepth = 0.0;
    result.rimNormalPerturbationWorld = float3(0.0, 0.0, 0.0);
    result.fissureFluxVectorWorld = float3(0.0, 0.0, 0.0);
    result.fissureTotalSolidAngle = 0.0;
    if (meltoutFraction >= 0.9999) {
        result.surfaceTemperatureKelvin = photometricMeanKelvin;
        result.exposedMagmaFraction = exposedArea;
        result.combinedRiftFactor = 1.0;
        result.riftCoreDepth = 1.0;
        result.detailVisibility = 1.0;
        return result;
    }

    // Distance-coupled effective footprint guarantees smooth C1 scale handoff across all altitudes (zero hard rings).
    const float effectiveVisibilityFootprint = max(visibilityFootprintMeters, eyeDistanceMeters * 0.0048);
    const float nearRiftLightingFade = 1.0 - smoothstep(28.0, 52.0, eyeDistanceMeters);
    float visibilitySum = 0.0, combinedRift = 0.0, weightedFoundering = 0.0, weightedAge = 0.0, attributeWeightSum = 0.0;
    float weightedRoughness = 0.0, maximumRiftCoreDepth = 0.0;
    float nearestClearMeters = 100.0, totalFissureSolidAngle = 0.0;
    float3 rimPerturbationWorld = float3(0.0, 0.0, 0.0), fissureFluxWorld = float3(0.0, 0.0, 0.0);

    [unroll]
    for (int scaleIndex = 0; scaleIndex < 4; ++scaleIndex) {
        const MagmaCrustScaleOriginUniforms scale = magmaUniforms.scales[scaleIndex];
        const float cellSizeMeters = scale.baseFractionAndCellSizeMeters.w;
        const float detailVisibility =
            computeGpuMagmaScaleVisibility(cellSizeMeters, scale.scaleDescriptorParameters.w, effectiveVisibilityFootprint);
        if (detailVisibility <= 1.0e-4) continue;

        const bool evaluateSecondaryEdge = (scaleIndex < 2) && (nearRiftLightingFade > 1.0e-3) && (detailVisibility > 0.02);
        const float maximumScaleRiftHalfWidth =
            scale.scaleDescriptorParameters.x * (0.86 + 0.44 * superheatFraction) * 1.48;
        const GpuMagmaVoronoiPlateHit hit = evaluateGpuMagmaVoronoiPlate3d(
            deltaWorldMeters, scale, evaluateSecondaryEdge, maximumScaleRiftHalfWidth + 3.4);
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
        const float scaleCoreDepth = saturate(1.0 - hit.edgeDistanceMeters / max(riftHalfWidth, 0.05));
        maximumRiftCoreDepth = max(maximumRiftCoreDepth, scaleCoreDepth * detailVisibility * scale.combineWeightsAndReserved.x);

        // Temperature-independent convective turnover period prevents global phase-jump re-glowing when temperature shifts;
        // slow margin-confined rollover replaces whole-plate LED flashing while cooling smoothly as sqrt(t) (Hon et al. 1994).
        const float effectivePeriod = max(45.0, scale.scaleDescriptorParameters.y * hit.platePeriodJitter * 1.45);
        const float cycleTotal = hit.platePhaseUnit + elapsedSeconds / effectivePeriod;
        const float cycle = cycleTotal - floor(cycleTotal);
        const float founderingEnd = 0.16;
        const float founderingPulse =
            smoothstep(0.0, 0.08, cycle) * (1.0 - smoothstep(founderingEnd - 0.06, founderingEnd + 0.10, cycle));
        const float rawMargin = 1.0 - smoothstep(0.0, 0.22 * cellSizeMeters, hit.edgeDistanceMeters);
        const float marginBias = rawMargin * rawMargin;
        const float resolvedFoundering =
            saturate(max(founderingPulse * 0.58 * marginBias, smoothstep(0.90, 1.0, cycle) * 0.20 * marginBias));
        const float coolingProgress = saturate((cycle - founderingEnd) / max(0.1, 0.90 - founderingEnd));
        const float shapedCooling = (coolingProgress > 0.0 && coolingProgress < 1.0) ? pow(coolingProgress, 0.45) : coolingProgress;
        const float resolvedAge =
            saturate(shapedCooling * (1.0 - 0.55 * resolvedFoundering) + 0.14 * hit.plateThicknessBias + 0.08 * hit.surfaceRoughness);

        visibilitySum += detailVisibility;
        const float scaleRiftWeight = scale.combineWeightsAndReserved.x * detailVisibility;
        combinedRift = max(combinedRift, scaleRiftWeight * resolvedRift);
        const float attributeWeight = scale.combineWeightsAndReserved.y * detailVisibility;
        weightedFoundering += attributeWeight * (detailVisibility * resolvedFoundering);
        weightedAge += attributeWeight * (meanAgeUnit + detailVisibility * (resolvedAge - meanAgeUnit));
        weightedRoughness += attributeWeight * hit.surfaceRoughness;
        attributeWeightSum += attributeWeight;

        if (detailVisibility > 0.02 && nearRiftLightingFade > 1.0e-3) {
            const float nearScaleInfluence = scaleRiftWeight * nearRiftLightingFade;
            accumulateFissureEdgeInfluence(
                hit.edgeDistanceMeters, riftHalfWidth, nearScaleInfluence, hit.fissureWallDirectionWorldUnit,
                nearestClearMeters, rimPerturbationWorld, fissureFluxWorld, totalFissureSolidAngle);
            if (evaluateSecondaryEdge) {
                accumulateFissureEdgeInfluence(
                    hit.secondaryEdgeDistanceMeters, riftHalfWidth, nearScaleInfluence,
                    hit.secondaryFissureWallDirectionWorldUnit, nearestClearMeters, rimPerturbationWorld,
                    fissureFluxWorld, totalFissureSolidAngle);
            }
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
    result.nearestFissureClearMeters = nearestClearMeters;
    result.riftCoreDepth = saturate(maximumRiftCoreDepth);
    result.rimNormalPerturbationWorld = rimPerturbationWorld;
    result.fissureFluxVectorWorld = fissureFluxWorld;
    result.fissureTotalSolidAngle = totalFissureSolidAngle;
    result.surfaceRoughnessSignal = attributeWeightSum > 1.0e-5 ? (weightedRoughness / attributeWeightSum) : 0.0;
    result.detailVisibility = clampedVisibility;
    return result;
}
