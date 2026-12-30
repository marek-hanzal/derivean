// VolumeStack Pass 4: Conjugate 3D brittle joint sets, block facet breakup, and sharp V-slot crevice carving.
#pragma once

#include "sparse-sdf/VolumeStackHorizons.slang"
#include "sparse-sdf/VolumeStackWarp.slang"

struct FractureBreakupResult {
    float signedDistanceMeters;
    float fractureProximity;
};

float evaluateJointSetCreviceDepth(SparseSdfGridUniforms grid, float3 warpedPointMeters, float3 jointNormalChart,
                                   float jointSpacingMeters, float apertureMeters, float bevelMeters,
                                   out float proximityOut) {
    proximityOut = 0.0;
    if (jointSpacingMeters <= 0.25 || apertureMeters <= 1.0e-4) {
        return 0.0;
    }
    const float phaseRadians =
        evaluateWorldLockedAxisPhaseRadians(grid, warpedPointMeters, jointNormalChart, jointSpacingMeters);
    const float normalizedCycle = phaseRadians * (1.0 / 6.28318530718);
    const float rawDistanceToPlaneMeters = min(normalizedCycle, 1.0 - normalizedCycle) * jointSpacingMeters;
    const float halfWidthMeters = max(apertureMeters * 0.55 + bevelMeters, 0.06);
    if (rawDistanceToPlaneMeters >= halfWidthMeters * 2.4) {
        return 0.0;
    }
    // Smooth the C^0 plane cusp with a bevel floor so analytical SDF normals never snap across zero-width slits.
    const float distanceToPlaneMeters =
        sqrt(rawDistanceToPlaneMeters * rawDistanceToPlaneMeters + bevelMeters * bevelMeters * 0.35);
    const float slotProfile = 1.0 - smoothstep(0.0, halfWidthMeters, distanceToPlaneMeters);
    const float shoulderProfile = 1.0 - smoothstep(0.0, halfWidthMeters * 2.2, distanceToPlaneMeters);
    proximityOut = shoulderProfile;
    return apertureMeters * (0.72 * slotProfile * slotProfile + 0.28 * shoulderProfile);
}

FractureBreakupResult evaluateFractureBreakup3D(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                                float currentSignedDistanceMeters, GpuColumnContextCell columnContext,
                                                GpuGeologicalStackRecipe recipe, StratigraphicWarpSample warpSample,
                                                StratigraphicHorizonSample horizonSample, float bandACarvingEnvelope) {
    FractureBreakupResult result;
    result.signedDistanceMeters = currentSignedDistanceMeters;
    result.fractureProximity = warpSample.faultProximity;

    const uint jointSetCount = uint(round(max(recipe.pass3ArchAndPrecipitate.w, 0.0)));
    const float fractureAperture = max(recipe.pass4FracturePrimary.w, 0.0);
    const float activeWeight = saturate(columnContext.gatesAndExposure.z) * bandACarvingEnvelope;
    if (jointSetCount == 0u || fractureAperture <= 1.0e-4 || activeWeight <= 1.0e-4) {
        return result;
    }

    const float nearSurfaceMask = 1.0 - smoothstep(2.5, 9.0, abs(currentSignedDistanceMeters));
    if (nearSurfaceMask <= 1.0e-4) {
        return result;
    }

    const float damage = saturate(columnContext.tectonicAndClimate.y);
    const float effectiveBrittleness =
        saturate(horizonSample.brittleness * (0.45 + 0.55 * damage) + 0.20 * warpSample.faultProximity);
    const float breakupThreshold = saturate(recipe.pass4And5Talus.x);
    const float slopeGradient = max(columnContext.elevationAndWater.w, 0.0);
    const float exposedRockSlopeGate = lerp(0.18, 1.0, smoothstep(0.28, 0.78, slopeGradient));
    const float fractureGate =
        smoothstep(breakupThreshold * 0.45, breakupThreshold + 0.30, effectiveBrittleness) *
        lerp(0.35, 1.0, saturate(columnContext.gatesAndExposure.y)) * exposedRockSlopeGate * activeWeight *
        nearSurfaceMask;
    if (fractureGate <= 1.0e-4) {
        return result;
    }

    const float jointDipRadians = clamp(recipe.pass4FracturePrimary.z, 0.35, 1.56);
    float sineDip;
    float cosineDip;
    sincos(jointDipRadians, sineDip, cosineDip);
    const float bevelMeters = max(recipe.pass4And5Talus.y, 0.02);

    // Primary joint set: dipping across strike/dip aligned with tectonic fabric.
    const float3 normalSet0 = normalize(warpSample.dipChartUnit * sineDip + float3(0.0, cosineDip, 0.0));
    float proximity0 = 0.0;
    float maximumCreviceDepth = evaluateJointSetCreviceDepth(
        grid, warpSample.warpedChartPointMeters, normalSet0, recipe.pass4FracturePrimary.x, fractureAperture,
        bevelMeters, proximity0);
    float maximumProximity = proximity0;

    // Secondary conjugate joint set: orthogonal or 60-deg rotated for columnar/blocky rock pillars.
    if (jointSetCount >= 2u) {
        const float3 normalSet1 = normalize(warpSample.strikeChartUnit * sineDip - float3(0.0, cosineDip, 0.0));
        float proximity1 = 0.0;
        const float crevice1 = evaluateJointSetCreviceDepth(
            grid, warpSample.warpedChartPointMeters, normalSet1, recipe.pass4FracturePrimary.y,
            fractureAperture * 0.88, bevelMeters, proximity1);
        maximumCreviceDepth = max(maximumCreviceDepth, crevice1);
        maximumProximity = max(maximumProximity, proximity1);
    }

    // Tertiary oblique shear joint set (hexagonal/polygonal column breakup when 3 sets are active).
    if (jointSetCount >= 3u) {
        const float3 obliqueAxis = normalize(warpSample.strikeChartUnit * 0.5 + warpSample.dipChartUnit * 0.8660254);
        const float3 normalSet2 = normalize(obliqueAxis * sineDip + float3(0.0, cosineDip * 0.5, 0.0));
        float proximity2 = 0.0;
        const float crevice2 = evaluateJointSetCreviceDepth(
            grid, warpSample.warpedChartPointMeters, normalSet2,
            0.5 * (recipe.pass4FracturePrimary.x + recipe.pass4FracturePrimary.y), fractureAperture * 0.76,
            bevelMeters, proximity2);
        maximumCreviceDepth = max(maximumCreviceDepth, crevice2);
        maximumProximity = max(maximumProximity, proximity2);
    }

    // Break up continuous crevices into realistic jointed rock segments.
    const float segmentBreak =
        0.55 + 0.45 * evaluateWorldLockedNoiseSigned(grid, chartPointMeters, max(recipe.pass4FracturePrimary.x * 1.4, 3.0), 0xD4C5A6u);
    const float appliedCreviceMeters = maximumCreviceDepth * fractureGate * saturate(segmentBreak);

    result.signedDistanceMeters = currentSignedDistanceMeters + appliedCreviceMeters;
    result.fractureProximity = saturate(max(result.fractureProximity, maximumProximity * fractureGate));
    return result;
}
