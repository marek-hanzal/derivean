// Cohesive VolumeStack Pass 4 (270 lines): conjugate 3D brittle joint sets, block facet breakup, and sharp V-slot
// crevice carving, with precomputed world-space joint plane basis & segment-break caching for Band A normal taps.
#pragma once

#include "sparse-sdf/VolumeStackHorizons.slang"
#include "sparse-sdf/VolumeStackPrismaticAndMegablocks.slang"
#include "sparse-sdf/VolumeStackWarp.slang"

struct FractureBreakupResult {
    float signedDistanceMeters;
    float fractureProximity;
    float exposedBlockRockMask;
    float blockAlbedoModulation;
    float blockMineralTintBias;
};

struct PrecomputedJointPlaneAxis {
    float3 worldNormalUnit;
    float anchorWholeCycles;
    float spacingMeters;
    float inverseSpacingMeters;
};

struct FractureCenterCache {
    uint jointSetCount;
    float4 segmentBreakValueAndGradient;
    PrecomputedJointPlaneAxis planeZero;
    PrecomputedJointPlaneAxis planeOne;
    PrecomputedJointPlaneAxis planeTwo;
    PrismaticAndMegablockCenterCache prismaticAndMegablockCache;
};

PrecomputedJointPlaneAxis buildPrecomputedJointPlaneAxis(SparseSdfGridUniforms grid, float3 chartNormalUnit,
                                                         float jointSpacingMeters) {
    PrecomputedJointPlaneAxis axis;
    axis.spacingMeters = jointSpacingMeters;
    if (jointSpacingMeters <= 0.25) {
        axis.worldNormalUnit = float3(0.0, 1.0, 0.0);
        axis.anchorWholeCycles = 0.0;
        axis.inverseSpacingMeters = 0.0;
        return axis;
    }
    const float3 worldAxisUnit = normalize(
        chartNormalUnit.x * grid.chartEastWorldAndRadius.xyz +
        chartNormalUnit.y * grid.chartUpWorldAndBandACutout.xyz +
        chartNormalUnit.z * grid.chartSouthWorldAndBandAOuter.xyz);
    axis.worldNormalUnit = worldAxisUnit;
    axis.inverseSpacingMeters = 1.0 / jointSpacingMeters;
    int unusedAnchorCellIndex;
    computeExactWorldLockedAxisCellAndFraction(grid, -grid.anchorWorldFractionAndSeedHigh.xyz, worldAxisUnit,
                                               jointSpacingMeters, unusedAnchorCellIndex, axis.anchorWholeCycles);
    return axis;
}

float evaluatePrecomputedJointPlaneCreviceDepth(float3 localWorldPointMeters, PrecomputedJointPlaneAxis axis,
                                                float apertureMeters, float bevelMeters, out float proximityOut) {
    proximityOut = 0.0;
    if (axis.inverseSpacingMeters <= 0.0 || apertureMeters <= 1.0e-4) {
        return 0.0;
    }
    const float normalizedCycle =
        frac(axis.anchorWholeCycles + dot(localWorldPointMeters, axis.worldNormalUnit) * axis.inverseSpacingMeters);
    const float rawDistanceToPlaneMeters = min(normalizedCycle, 1.0 - normalizedCycle) * axis.spacingMeters;
    const float effectiveApertureMeters = min(apertureMeters, 0.21);
    const float halfWidthMeters = max(effectiveApertureMeters * 2.60 + bevelMeters, 0.30);
    if (rawDistanceToPlaneMeters >= halfWidthMeters * 2.4) {
        return 0.0;
    }
    // Smooth the C^0 plane cusp with a bevel floor and Lipschitz-bounded width/profile (|grad crevice| <= 0.40) so
    // sheer chasm walls retain crisp 18-24 cm Pass 4a vertical V-clefts without floating slivers.
    const float distanceToPlaneMeters =
        sqrt(rawDistanceToPlaneMeters * rawDistanceToPlaneMeters + bevelMeters * bevelMeters * 0.35);
    const float slotProfile = 1.0 - smoothstep(0.0, halfWidthMeters, distanceToPlaneMeters);
    const float shoulderProfile = 1.0 - smoothstep(0.0, halfWidthMeters * 2.2, distanceToPlaneMeters);
    proximityOut = shoulderProfile;
    return effectiveApertureMeters * (0.45 * slotProfile + 0.55 * shoulderProfile);
}

FractureCenterCache prepareFractureCenterCacheWithContext3D(
    SparseSdfGridUniforms grid, float3 chartPointMeters, GpuColumnContextCell columnContext,
    GpuGeologicalStackRecipe recipe, StratigraphicWarpSample warpSample, bool computeGradient,
    bool capturePrismaticAndMegablockCells) {
    FractureCenterCache cache;
    const uint jointSetCount = uint(round(max(recipe.pass3ArchAndPrecipitate.w, 0.0)));
    cache.jointSetCount = jointSetCount;
    cache.segmentBreakValueAndGradient = float4(1.0, 0.0, 0.0, 0.0);
    cache.planeZero = buildPrecomputedJointPlaneAxis(grid, float3(0.0, 1.0, 0.0), 0.0);
    cache.planeOne = cache.planeZero;
    cache.planeTwo = cache.planeZero;
    cache.prismaticAndMegablockCache = preparePrismaticAndMegablockCenterCache3D(
        grid, chartPointMeters, columnContext, recipe, capturePrismaticAndMegablockCells);

    const float fractureAperture = max(recipe.pass4FracturePrimary.w, 0.0);
    if (jointSetCount == 0u || fractureAperture <= 1.0e-4) {
        return cache;
    }

    const float jointDipRadians = clamp(recipe.pass4FracturePrimary.z, 0.35, 1.56);
    float sineDip;
    float cosineDip;
    sincos(jointDipRadians, sineDip, cosineDip);

    const float3 normalSet0 = normalize(warpSample.dipChartUnit * sineDip + float3(0.0, cosineDip, 0.0));
    cache.planeZero = buildPrecomputedJointPlaneAxis(grid, normalSet0, recipe.pass4FracturePrimary.x);
    if (jointSetCount >= 2u) {
        const float3 normalSet1 = normalize(warpSample.strikeChartUnit * sineDip - float3(0.0, cosineDip, 0.0));
        cache.planeOne = buildPrecomputedJointPlaneAxis(grid, normalSet1, recipe.pass4FracturePrimary.y);
    }
    if (jointSetCount >= 3u) {
        const float3 obliqueAxis = normalize(warpSample.strikeChartUnit * 0.5 + warpSample.dipChartUnit * 0.8660254);
        const float3 normalSet2 = normalize(obliqueAxis * sineDip + float3(0.0, cosineDip * 0.5, 0.0));
        cache.planeTwo = buildPrecomputedJointPlaneAxis(
            grid, normalSet2, 0.5 * (recipe.pass4FracturePrimary.x + recipe.pass4FracturePrimary.y));
    }
    const float segmentBreakWavelength = max(recipe.pass4FracturePrimary.x * 1.4, 3.0);
    if (computeGradient) {
        const float4 segmentBreakRaw = evaluateExactWorldLockedNoiseValueAndGradientChart(
            grid, chartPointMeters, segmentBreakWavelength, 0xD4C5A6u);
        cache.segmentBreakValueAndGradient = float4(0.55 + 0.45 * segmentBreakRaw.x, 0.45 * segmentBreakRaw.yzw);
    } else {
        cache.segmentBreakValueAndGradient = float4(
            0.55 + 0.45 * evaluateExactWorldLockedNoiseSigned(grid, chartPointMeters, segmentBreakWavelength, 0xD4C5A6u),
            0.0, 0.0, 0.0);
    }
    return cache;
}

FractureCenterCache prepareFractureCenterCache3D(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                                 GpuGeologicalStackRecipe recipe, StratigraphicWarpSample warpSample,
                                                 bool computeGradient) {
    GpuColumnContextCell emptyContext = (GpuColumnContextCell)0;
    return prepareFractureCenterCacheWithContext3D(
        grid, chartPointMeters, emptyContext, recipe, warpSample, computeGradient, false);
}

float evaluateConjugateFractureGate(float currentSignedDistanceMeters, GpuColumnContextCell columnContext,
                                    GpuGeologicalStackRecipe recipe, StratigraphicWarpSample warpSample,
                                    StratigraphicHorizonSample horizonSample, float bandACarvingEnvelope,
                                    float4 smoothedSlopeGateProfile = float4(-1.0, 0.0, 0.0, 0.0)) {
    const float columnarAttenuation = 1.0 - smoothstep(0.15, 0.55, saturate(recipe.pass4ColumnarCooling.x));
    const float activeWeight = saturate(columnContext.gatesAndExposure.z) * bandACarvingEnvelope * columnarAttenuation;
    const float nearSurfaceMask = 1.0 - smoothstep(2.5, 9.0, abs(currentSignedDistanceMeters));
    if (activeWeight <= 1.0e-4 || nearSurfaceMask <= 1.0e-4) {
        return 0.0;
    }
    const float damage = saturate(columnContext.tectonicAndClimate.y);
    const float effectiveBrittleness =
        saturate(horizonSample.brittleness * (0.45 + 0.55 * damage) + 0.20 * warpSample.faultProximity);
    const float breakupThreshold = saturate(recipe.pass4And5Talus.x);
    const float slopeGradient = max(columnContext.elevationAndWater.w, 0.0);
    // Suppress vertical joint slits completely on gentle soil-capped hilltops while using 7-ring smoothed cliff gates
    // so steep rims never create sharp horizontal slope-gate discontinuities.
    const float soilMantleMask =
        smoothstep(0.02, 0.15, max(recipe.pass5Soil.y, 0.0)) * saturate(columnContext.gatesAndExposure.x);
    const float smoothedCliffSlopeGate =
        smoothedSlopeGateProfile.x >= 0.0 ? smoothedSlopeGateProfile.x : smoothstep(0.28, 1.05, slopeGradient);
    const float exposedRockSlopeGate = lerp(lerp(0.14, 0.0, soilMantleMask), 1.0, smoothedCliffSlopeGate);
    return smoothstep(breakupThreshold * 0.45, breakupThreshold + 0.30, effectiveBrittleness) *
           lerp(0.35, 1.0, saturate(columnContext.gatesAndExposure.y)) * exposedRockSlopeGate * activeWeight *
           nearSurfaceMask;
}

FractureBreakupResult evaluateFractureBreakupFromCache3D(
    SparseSdfGridUniforms grid, float3 chartPointMeters, float currentSignedDistanceMeters,
    GpuColumnContextCell columnContext, GpuGeologicalStackRecipe recipe, StratigraphicWarpSample warpSample,
    StratigraphicHorizonSample horizonSample, float bandACarvingEnvelope, FractureCenterCache cache,
    float3 offsetFromCenterMeters, float2 terrainGradientXZ = float2(0.0, 0.0),
    float baseSignedDistanceMeters = 1.0e6, float4 smoothedSlopeGateProfile = float4(-1.0, 0.0, 0.0, 0.0),
    bool suppressStandingColumnarSdf = false) {
    FractureBreakupResult result;
    result.signedDistanceMeters = currentSignedDistanceMeters;
    result.fractureProximity = warpSample.faultProximity * bandACarvingEnvelope;
    result.exposedBlockRockMask = 0.0;
    result.blockAlbedoModulation = 1.0;
    result.blockMineralTintBias = 0.0;

    const float fractureAperture = max(recipe.pass4FracturePrimary.w, 0.0);
    if (cache.jointSetCount > 0u && fractureAperture > 1.0e-4) {
        const float fractureGate = evaluateConjugateFractureGate(
            currentSignedDistanceMeters, columnContext, recipe, warpSample, horizonSample, bandACarvingEnvelope,
            smoothedSlopeGateProfile);
        const float slopeGradient = max(columnContext.elevationAndWater.w, 0.0);
        if (fractureGate > 1.0e-4) {
            const float3 warpedPoint = warpSample.warpedChartPointMeters;
            const float3 localWorldPointMeters =
                grid.anchorWorldFractionAndSeedHigh.xyz +
                warpedPoint.x * grid.chartEastWorldAndRadius.xyz +
                warpedPoint.y * grid.chartUpWorldAndBandACutout.xyz +
                warpedPoint.z * grid.chartSouthWorldAndBandAOuter.xyz;
            const float bevelMeters = max(recipe.pass4And5Talus.y, 0.02);

            float proximity0 = 0.0;
            float maximumCreviceDepth = evaluatePrecomputedJointPlaneCreviceDepth(
                localWorldPointMeters, cache.planeZero, fractureAperture, bevelMeters, proximity0);
            float maximumProximity = proximity0;

            if (cache.jointSetCount >= 2u) {
                float proximity1 = 0.0;
                const float crevice1 = evaluatePrecomputedJointPlaneCreviceDepth(
                    localWorldPointMeters, cache.planeOne, fractureAperture * 0.88, bevelMeters, proximity1);
                maximumCreviceDepth = max(maximumCreviceDepth, crevice1);
                maximumProximity = max(maximumProximity, proximity1);
            }

            if (cache.jointSetCount >= 3u) {
                float proximity2 = 0.0;
                const float crevice2 = evaluatePrecomputedJointPlaneCreviceDepth(
                    localWorldPointMeters, cache.planeTwo, fractureAperture * 0.76, bevelMeters, proximity2);
                maximumCreviceDepth = max(maximumCreviceDepth, crevice2);
                maximumProximity = max(maximumProximity, proximity2);
            }

            const float segmentBreak =
                saturate(cache.segmentBreakValueAndGradient.x +
                         dot(cache.segmentBreakValueAndGradient.yzw, offsetFromCenterMeters));
            const float narrowCrownFractureGuard =
                smoothedSlopeGateProfile.x >= 0.0 ? smoothedSlopeGateProfile.w : 1.0;
            const float appliedCreviceMeters =
                maximumCreviceDepth * fractureGate * segmentBreak * narrowCrownFractureGuard;
            result.signedDistanceMeters = currentSignedDistanceMeters + appliedCreviceMeters;
            result.fractureProximity = saturate(max(result.fractureProximity, maximumProximity * fractureGate));
        }
    }

    const float resolvedBaseSignedDistanceMeters =
        baseSignedDistanceMeters < 1.0e5 ? baseSignedDistanceMeters : currentSignedDistanceMeters;
    const PrismaticAndMegablockResult pass4BResult = evaluatePrismaticAndMegablockPass4B(
        grid, chartPointMeters, result.signedDistanceMeters, columnContext, recipe, bandACarvingEnvelope,
        offsetFromCenterMeters, terrainGradientXZ, cache.prismaticAndMegablockCache, resolvedBaseSignedDistanceMeters,
        smoothedSlopeGateProfile, suppressStandingColumnarSdf);
    result.signedDistanceMeters = pass4BResult.signedDistanceMeters;
    result.fractureProximity = saturate(max(result.fractureProximity, pass4BResult.creviceProximity));
    result.exposedBlockRockMask = pass4BResult.exposedBlockRockMask;
    result.blockAlbedoModulation = pass4BResult.blockAlbedoModulation;
    result.blockMineralTintBias = pass4BResult.blockMineralTintBias;
    return result;
}

FractureBreakupResult evaluateFractureBreakup3D(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                                float currentSignedDistanceMeters, GpuColumnContextCell columnContext,
                                                GpuGeologicalStackRecipe recipe, StratigraphicWarpSample warpSample,
                                                StratigraphicHorizonSample horizonSample, float bandACarvingEnvelope,
                                                float2 terrainGradientXZ = float2(0.0, 0.0),
                                                float baseSignedDistanceMeters = 1.0e6,
                                                float4 smoothedSlopeGateProfile = float4(-1.0, 0.0, 0.0, 0.0),
                                                bool suppressStandingColumnarSdf = false) {
    const uint jointSetCount = uint(round(max(recipe.pass3ArchAndPrecipitate.w, 0.0)));
    const float fractureAperture = max(recipe.pass4FracturePrimary.w, 0.0);
    const float activeWeight = saturate(columnContext.gatesAndExposure.z) * bandACarvingEnvelope;
    const bool hasConjugateJoints = (jointSetCount > 0u && fractureAperture > 1.0e-4);
    const bool hasPrismaticOrBlocks =
        (recipe.pass4ColumnarCooling.x > 1.0e-3 || recipe.pass4FacetedAndMegablocks.x > 1.0e-3 ||
         recipe.pass4FacetedAndMegablocks.z > 1.0e-3);
    if ((!hasConjugateJoints && !hasPrismaticOrBlocks) || activeWeight <= 1.0e-4 ||
        abs(currentSignedDistanceMeters) >= 12.0) {
        FractureBreakupResult passthrough;
        passthrough.signedDistanceMeters = currentSignedDistanceMeters;
        passthrough.fractureProximity = warpSample.faultProximity * bandACarvingEnvelope;
        passthrough.exposedBlockRockMask = 0.0;
        passthrough.blockAlbedoModulation = 1.0;
        passthrough.blockMineralTintBias = 0.0;
        return passthrough;
    }
    const FractureCenterCache cache = prepareFractureCenterCacheWithContext3D(
        grid, chartPointMeters, columnContext, recipe, warpSample, false, false);
    return evaluateFractureBreakupFromCache3D(grid, chartPointMeters, currentSignedDistanceMeters, columnContext,
                                              recipe, warpSample, horizonSample, bandACarvingEnvelope, cache,
                                              float3(0.0, 0.0, 0.0), terrainGradientXZ, baseSignedDistanceMeters,
                                              smoothedSlopeGateProfile, suppressStandingColumnarSdf);
}
