// Unified GPU VolumeStack evaluator: fast scalar SDF (shared identically by Brick Baking and 144 KB Jolt Collision
// Bubble), center-cached scalar SDF for Band A 4-tap tetrahedron normals (reusing Pass 1 warp Jacobian, Pass 2 horizon
// bracket, Pass 4 precomputed world joint planes, and Pass 5 slow modulators while keeping Pass 3 erosion & Pass 5
// scree exact), plus single-hit full optical surface evaluation into ResolvedSurfaceSample.
#pragma once

#include "sparse-sdf/VolumeStackFastResolveOptics.slang"

bool tryComputeVolumeStackBaseDistanceAndGate(float3 chartPointMeters, GpuColumnContextCell columnContext,
                                              GpuGeologicalStackRecipe recipe, float bandACarvingEnvelope,
                                              out float baseSignedDistanceMetersOut, out float stackWeightOut,
                                              bool hasPrecomputedBaseSignedDistance = false,
                                              float precomputedBaseSignedDistanceMeters = 0.0) {
    if (hasPrecomputedBaseSignedDistance) {
        baseSignedDistanceMetersOut = precomputedBaseSignedDistanceMeters;
    } else {
        const float solidBedElevationMeters = columnContext.elevationAndWater.x;
        const float slopeGradient = max(columnContext.elevationAndWater.w, 0.0);
        baseSignedDistanceMetersOut =
            (chartPointMeters.y - solidBedElevationMeters) * rsqrt(1.0 + slopeGradient * slopeGradient);
    }
    stackWeightOut = saturate(columnContext.gatesAndExposure.z);
    if (stackWeightOut <= 1.0e-4 || bandACarvingEnvelope <= 1.0e-4) {
        return false;
    }
    const float overhangEnvelope =
        max(recipe.pass3OverhangAndArch.x, 12.0) + max(recipe.pass4And5Talus.w, 0.0) +
        max(recipe.pass5Cryosphere.y, 0.0) +
        max(recipe.pass4FacetedAndMegablocks.w, 0.0) * saturate(recipe.pass4FacetedAndMegablocks.z) +
        max(recipe.pass4ColumnarCooling.w, 0.0) * saturate(recipe.pass4ColumnarCooling.x) + 6.0;
    return abs(baseSignedDistanceMetersOut) <= overhangEnvelope;
}

// Fast scalar-only signed distance evaluation (meters; negative = solid rock/mantle, positive = air).
// Persistent brick baking and Jolt collision bubble pass bandACarvingEnvelope = 1.0 so cached bricks remain 100%
// world-locked and observer-independent; Band A raymarch/resolve applies dynamic [125..148 m] convergence.
float evaluateVolumeStackSignedDistanceMeters(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                              GpuColumnContextCell columnContext, GpuGeologicalStackRecipe recipe,
                                              VolumeStackStratigraphyBuffer stratigraphyRecords, uint stratigraphyIndex,
                                              float filterWidthMeters, float bandACarvingEnvelope,
                                              float2 terrainGradientXZ = float2(0.0, 0.0),
                                              float4 terraceStepProfile = float4(0.0, 0.0, 0.0, 0.0),
                                              bool hasPrecomputedBaseSignedDistance = false,
                                              float precomputedBaseSignedDistanceMeters = 0.0,
                                              float4 smoothedSlopeGateProfile = float4(-1.0, 0.0, 0.0, 0.0),
                                              bool suppressStandingColumnarSdf = false) {
    float baseSignedDistanceMeters = 0.0;
    float stackWeight = 0.0;
    if (!tryComputeVolumeStackBaseDistanceAndGate(chartPointMeters, columnContext, recipe, bandACarvingEnvelope,
                                                  baseSignedDistanceMeters, stackWeight,
                                                  hasPrecomputedBaseSignedDistance,
                                                  precomputedBaseSignedDistanceMeters)) {
        return baseSignedDistanceMeters;
    }

    const StratigraphicWarpSample warpSample =
        evaluateStratigraphicWarp3D(grid, chartPointMeters, columnContext, recipe, filterWidthMeters);
    const StratigraphicHorizonSample horizonSample = evaluateStratigraphicHorizons3D(
        stratigraphyRecords, stratigraphyIndex, columnContext, recipe,
        warpSample.stratigraphicDepthBelowReferenceMeters, filterWidthMeters, false);
    const DifferentialErosionResult erosionResult = evaluateDifferentialErosion3D(
        grid, chartPointMeters, baseSignedDistanceMeters, columnContext, recipe, warpSample, horizonSample,
        bandACarvingEnvelope, terraceStepProfile, smoothedSlopeGateProfile);
    const FractureBreakupResult fractureResult = evaluateFractureBreakup3D(
        grid, chartPointMeters, erosionResult.signedDistanceMeters, columnContext, recipe, warpSample, horizonSample,
        bandACarvingEnvelope, terrainGradientXZ, baseSignedDistanceMeters, smoothedSlopeGateProfile,
        suppressStandingColumnarSdf);
    const SurficialMantleResult mantleResult = evaluateSurficialMantle3D(
        grid, chartPointMeters, fractureResult.signedDistanceMeters, baseSignedDistanceMeters, columnContext, recipe,
        horizonSample, erosionResult, fractureResult, bandACarvingEnvelope, false, smoothedSlopeGateProfile);
    return lerp(baseSignedDistanceMeters, mantleResult.signedDistanceMeters, stackWeight);
}

struct VolumeStackTetrahedronCache {
    StratigraphicWarpSample centerWarpSample;
    StratigraphicHorizonBracket centerHorizonBracket;
    FractureCenterCache fractureCache;
    SurficialMantleSlowModulators mantleSlowModulators;
};

VolumeStackTetrahedronCache prepareVolumeStackTetrahedronCache(
    SparseSdfGridUniforms grid, float3 hitChartPointMeters, GpuColumnContextCell columnContext,
    GpuGeologicalStackRecipe recipe, VolumeStackStratigraphyBuffer stratigraphyRecords, uint stratigraphyIndex,
    float filterWidthMeters, float bandACarvingEnvelope, out StratigraphicHorizonSample centerHorizonSampleOut) {
    VolumeStackTetrahedronCache cache;
    cache.centerWarpSample = evaluateStratigraphicWarpWithJacobian3D(
        grid, hitChartPointMeters, columnContext, recipe, filterWidthMeters);
    centerHorizonSampleOut = evaluateStratigraphicHorizonsAndBracket3D(
        stratigraphyRecords, stratigraphyIndex, columnContext, recipe,
        cache.centerWarpSample.stratigraphicDepthBelowReferenceMeters, filterWidthMeters, true,
        cache.centerHorizonBracket);
    cache.fractureCache = prepareFractureCenterCacheWithContext3D(
        grid, hitChartPointMeters, columnContext, recipe, cache.centerWarpSample, true, bandACarvingEnvelope > 1.0e-3);
    cache.mantleSlowModulators = evaluateSurficialMantleSlowModulators3D(
        grid, hitChartPointMeters, columnContext, recipe, max(bandACarvingEnvelope, 1.0), true);
    return cache;
}

float evaluateVolumeStackSignedDistanceFromCenterCache(
    SparseSdfGridUniforms grid, float3 chartPointMeters, float3 offsetFromCenterMeters,
    VolumeStackTetrahedronCache centerCache, GpuColumnContextCell columnContext, GpuGeologicalStackRecipe recipe,
    VolumeStackStratigraphyBuffer stratigraphyRecords, uint stratigraphyIndex, float filterWidthMeters,
    float bandACarvingEnvelope, float2 terrainGradientXZ = float2(0.0, 0.0),
    float4 terraceStepProfile = float4(0.0, 0.0, 0.0, 0.0)) {
    float baseSignedDistanceMeters = 0.0;
    float stackWeight = 0.0;
    if (!tryComputeVolumeStackBaseDistanceAndGate(chartPointMeters, columnContext, recipe, bandACarvingEnvelope,
                                                  baseSignedDistanceMeters, stackWeight)) {
        return baseSignedDistanceMeters;
    }

    const float3 linearizedWarpOffsetMeters =
        evaluateLinearizedWarpOffsetMeters(centerCache.centerWarpSample.warpJacobian, offsetFromCenterMeters);
    const StratigraphicWarpSample warpSample = finalizeStratigraphicWarp3D(
        grid, chartPointMeters, linearizedWarpOffsetMeters, centerCache.centerWarpSample.warpJacobian, columnContext,
        recipe, filterWidthMeters);
    const StratigraphicHorizonSample horizonSample = evaluateStratigraphicHorizonFromBracket3D(
        stratigraphyRecords, stratigraphyIndex, columnContext, recipe,
        warpSample.stratigraphicDepthBelowReferenceMeters, filterWidthMeters, centerCache.centerHorizonBracket);
    const DifferentialErosionResult erosionResult = evaluateDifferentialErosion3D(
        grid, chartPointMeters, baseSignedDistanceMeters, columnContext, recipe, warpSample, horizonSample, 1.0,
        terraceStepProfile);
    const FractureBreakupResult fractureResult = evaluateFractureBreakupFromCache3D(
        grid, chartPointMeters, erosionResult.signedDistanceMeters, columnContext, recipe, warpSample, horizonSample,
        1.0, centerCache.fractureCache, offsetFromCenterMeters, terrainGradientXZ);
    const SurficialMantleResult mantleResult = evaluateSurficialMantleWithSlowModulators3D(
        grid, chartPointMeters, fractureResult.signedDistanceMeters, baseSignedDistanceMeters, columnContext, recipe,
        horizonSample, erosionResult, fractureResult, 1.0, centerCache.mantleSlowModulators, offsetFromCenterMeters,
        false);
    const float worldLockedSignedDistanceMeters =
        lerp(baseSignedDistanceMeters, mantleResult.signedDistanceMeters, stackWeight);
    return lerp(baseSignedDistanceMeters, worldLockedSignedDistanceMeters, bandACarvingEnvelope);
}

// Single-hit full 5-pass optical surface evaluation reusing precomputed center warp, horizon, and slow modulators.
ResolvedSurfaceSample evaluateVolumeStackSurfaceSampleFromCenterCache(
    SparseSdfGridUniforms grid, float3 hitChartPointMeters, float3 hitChartNormalUnit, float3 hitOutwardUnit,
    float pixelConeRadiusMeters, float analyticalScaledCurvature, GpuColumnContextCell columnContext,
    GpuGeologicalStackRecipe recipe, VolumeStackTetrahedronCache centerCache,
    StratigraphicHorizonSample centerHorizonSample, float bandACarvingEnvelope,
    out float centerSignedDistanceMetersOut, uint outputChannelIdentifier,
    float2 terrainGradientXZ = float2(0.0, 0.0), float4 terraceStepProfile = float4(0.0, 0.0, 0.0, 0.0)) {
    const float solidBedElevationMeters = columnContext.elevationAndWater.x;
    const float slopeGradient = max(columnContext.elevationAndWater.w, 0.0);
    const float inverseSlopeMagnitude = rsqrt(1.0 + slopeGradient * slopeGradient);
    const float baseSignedDistanceMeters =
        outputChannelIdentifier == visibilityChannelSparseSignedDistanceField
            ? ((hitChartPointMeters.y - solidBedElevationMeters) * inverseSlopeMagnitude)
            : 0.0;

    const DifferentialErosionResult erosionResult = evaluateDifferentialErosion3D(
        grid, hitChartPointMeters, baseSignedDistanceMeters, columnContext, recipe, centerCache.centerWarpSample,
        centerHorizonSample, bandACarvingEnvelope, terraceStepProfile);
    const FractureBreakupResult fractureResult = evaluateFractureBreakupFromCache3D(
        grid, hitChartPointMeters, erosionResult.signedDistanceMeters, columnContext, recipe,
        centerCache.centerWarpSample, centerHorizonSample, bandACarvingEnvelope, centerCache.fractureCache,
        float3(0.0, 0.0, 0.0), terrainGradientXZ);
    const SurficialMantleResult mantleResult = evaluateSurficialMantleWithSlowModulators3D(
        grid, hitChartPointMeters, fractureResult.signedDistanceMeters, baseSignedDistanceMeters, columnContext, recipe,
        centerHorizonSample, erosionResult, fractureResult, bandACarvingEnvelope, centerCache.mantleSlowModulators,
        float3(0.0, 0.0, 0.0), true, float4(-1.0, 0.0, 0.0, 0.0), hitChartNormalUnit);
    centerSignedDistanceMetersOut =
        lerp(baseSignedDistanceMeters, mantleResult.signedDistanceMeters, saturate(columnContext.gatesAndExposure.z));
    return packResolvedVolumeStackSurfaceSample(
        grid, hitChartPointMeters, hitChartNormalUnit, hitOutwardUnit, pixelConeRadiusMeters, analyticalScaledCurvature,
        columnContext, centerCache.centerWarpSample, centerHorizonSample, erosionResult, fractureResult, mantleResult,
        outputChannelIdentifier);
}

// Single-hit full 5-pass optical surface evaluation packing a complete 32-byte Unified Visibility ResolvedSurfaceSample.
ResolvedSurfaceSample evaluateVolumeStackSurfaceSample(
    PlanetSurfaceUniforms surfaceUniforms, SparseSdfGridUniforms grid, float3 hitChartPointMeters,
    float3 hitChartNormalUnit, float3 hitOutwardUnit, float eyeDistanceMeters, float pixelConeRadiusMeters,
    float analyticalScaledCurvature, GpuColumnContextCell columnContext, GpuGeologicalStackRecipe recipe,
    VolumeStackStratigraphyBuffer stratigraphyRecords, uint stratigraphyIndex, float filterWidthMeters,
    float bandACarvingEnvelope, out float centerSignedDistanceMetersOut,
    uint outputChannelIdentifier = visibilityChannelSparseSignedDistanceField) {
    VolumeStackTetrahedronCache cache;
    cache.centerWarpSample =
        evaluateStratigraphicWarp3D(grid, hitChartPointMeters, columnContext, recipe, filterWidthMeters);
    const StratigraphicHorizonSample horizonSample = evaluateStratigraphicHorizons3D(
        stratigraphyRecords, stratigraphyIndex, columnContext, recipe,
        cache.centerWarpSample.stratigraphicDepthBelowReferenceMeters, filterWidthMeters, true);
    cache.centerHorizonBracket = makeEmptyStratigraphicHorizonBracket();
    cache.fractureCache = prepareFractureCenterCacheWithContext3D(
        grid, hitChartPointMeters, columnContext, recipe, cache.centerWarpSample, false, bandACarvingEnvelope > 1.0e-3);
    cache.mantleSlowModulators = evaluateSurficialMantleSlowModulators3D(
        grid, hitChartPointMeters, columnContext, recipe, bandACarvingEnvelope, false);
    return evaluateVolumeStackSurfaceSampleFromCenterCache(
        grid, hitChartPointMeters, hitChartNormalUnit, hitOutwardUnit, pixelConeRadiusMeters, analyticalScaledCurvature,
        columnContext, recipe, cache, horizonSample, bandACarvingEnvelope, centerSignedDistanceMetersOut,
        outputChannelIdentifier);
}
