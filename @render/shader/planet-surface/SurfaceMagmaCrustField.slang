// Multi-scale magma-ocean crust thermal, rift, foundering, and Wien photometric mean field evaluator matching CPU
// EvaluateMagmaOceanCrust.cpp & EvaluateMagmaCrustVoronoi.hpp across Scales 0, 1, and 2 with seamless distance fade.
#pragma once

#include "planet-surface/SurfaceMagmaCrustVoronoi.slang"
#include "planet-surface/SurfaceNoisePrimitives.slang"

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

float computeGpuResolvedMagmaRift(float edgeDistanceMeters, float riftHalfWidth, float edgeFilterWidthMeters) {
    const float transitionMeters = max(0.20 * riftHalfWidth, 0.65 * edgeFilterWidthMeters);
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
    float visibilityFootprintMeters, float eyeDistanceMeters, float edgeRockBreakupNormalized
) {
    GpuMagmaCrustFieldSample result = (GpuMagmaCrustFieldSample)0;
    const float solidusKelvin = magmaUniforms.stateParameters.z;
    const float liquidusKelvin = magmaUniforms.stateParameters.w;
    const float elapsedSeconds = magmaUniforms.stateParameters.y;
    const float superheatFraction = saturate((bulkTemperatureKelvin - solidusKelvin) / max(1.0, liquidusKelvin - solidusKelvin));
    const float meltoutFraction = smoothstep(2600.0, 3200.0, bulkTemperatureKelvin);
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
    const float closeJaggedWeight = 1.0 - smoothstep(18.0, 68.0, eyeDistanceMeters);
    float visibilitySum = 0.0, combinedRift = 0.0, weightedFoundering = 0.0, weightedAge = 0.0, attributeWeightSum = 0.0;
    float weightedRoughness = 0.0, bestEdgeScore = 1.0e9;

    [unroll]
    for (int scaleIndex = 0; scaleIndex < 3; ++scaleIndex) {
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
        // Subtle centimeter-scale rocky fracture jag along crack edges up close (zero shift to macro plate centers).
        const float jaggedEdgeDistance = max(
            0.0, hit.edgeDistanceMeters + edgeRockBreakupNormalized * min(0.28 * riftHalfWidth, 0.16) * closeJaggedWeight);
        const float resolvedRift = computeGpuResolvedMagmaRift(jaggedEdgeDistance, riftHalfWidth, anisotropicEdgeFootprint);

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

        const float clearEdgeMeters = max(jaggedEdgeDistance - riftHalfWidth, 0.0) / max(detailVisibility, 0.25);
        if (detailVisibility > 0.05 && clearEdgeMeters < bestEdgeScore) {
            bestEdgeScore = clearEdgeMeters;
            result.dominantEdgeDistanceMeters = jaggedEdgeDistance;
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

float evaluateThermalContractionHairlineCrack(float2 chartMeters, float scaleMeters, float pixelFootprintMeters,
                                              out float cellStressOut) {
    const float2 scaled = chartMeters / scaleMeters;
    const float2 warp = float2(
        sin(scaled.y * 2.3 + scaled.x * 0.8) * 0.22 + cos(scaled.x * 4.1 - scaled.y * 2.2) * 0.09,
        cos(scaled.x * 2.5 - scaled.y * 1.1) * 0.22 + sin(scaled.y * 3.9 + scaled.x * 2.4) * 0.09);
    const float2 warped = scaled + warp;
    const float2 cellFloor = floor(warped);
    const float2 local = warped - cellFloor;
    const int2 baseCell = int2(cellFloor);

    float bestSquared = 1.0e9, secondSquared = 1.0e9;
    float2 bestOffset = float2(0.0, 0.0), secondOffset = float2(1.0, 0.0);
    uint3 bestKey = uint3(0u, 0u, 0u);
    [unroll]
    for (int offsetY = -1; offsetY <= 1; ++offsetY) {
        [unroll]
        for (int offsetX = -1; offsetX <= 1; ++offsetX) {
            const uint3 hashKey = uint3(asuint(baseCell.x + offsetX + 0x20000000),
                                        asuint(baseCell.y + offsetY + 0x20000000), 917u);
            const float2 jitter = float2(surfaceGrainHash(hashKey), surfaceGrainHash(hashKey + uint3(37u, 91u, 151u)));
            const float2 offset = float2(float(offsetX), float(offsetY)) + (0.12 + 0.76 * jitter) - local;
            const float distanceSquared = dot(offset, offset);
            if (distanceSquared < bestSquared) {
                secondSquared = bestSquared; secondOffset = bestOffset;
                bestSquared = distanceSquared; bestOffset = offset; bestKey = hashKey;
            } else if (distanceSquared < secondSquared) {
                secondSquared = distanceSquared; secondOffset = offset;
            }
        }
    }
    cellStressOut = surfaceGrainHash(bestKey + uint3(193u, 61u, 277u));
    const float2 separation = secondOffset - bestOffset;
    const float separationLength = length(separation);
    const float edgeDistanceMeters =
        (separationLength > 1.0e-5 ? max(0.0, dot(0.5 * (bestOffset + secondOffset), separation / separationLength)) : 1.0) *
        scaleMeters;
    const float crackHalfWidth = max(0.014, pixelFootprintMeters * 0.80);
    return 1.0 - smoothstep(crackHalfWidth * 0.30, crackHalfWidth * 2.2, edgeDistanceMeters);
}
