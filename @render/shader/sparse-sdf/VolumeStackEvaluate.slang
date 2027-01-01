// Unified GPU VolumeStack optical surface evaluator: composes @terrain pure scalar SDF evaluation
// (VolumeStackSignedDistance.slang) with @render visibility-buffer optical packing (VolumeStackFastResolveOptics.slang).
#pragma once

#include "sparse-sdf/EvaluateVolumetricGeochemicalVeins.slang"
#include "sparse-sdf/VolumeStackFastResolveOptics.slang"
#include "sparse-sdf/VolumeStackSignedDistance.slang"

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

    DifferentialErosionResult erosionResult = evaluateDifferentialErosion3D(
        grid, hitChartPointMeters, baseSignedDistanceMeters, columnContext, recipe, centerCache.centerWarpSample,
        centerHorizonSample, bandACarvingEnvelope, terraceStepProfile);
    const SurfaceAnchorSlotSdfResult anchorSlotResult = evaluateSurfaceAnchorSlotSdf3D(
        grid, hitChartPointMeters, erosionResult.signedDistanceMeters, baseSignedDistanceMeters, columnContext, recipe,
        centerCache.centerWarpSample, centerHorizonSample, bandACarvingEnvelope);
    erosionResult.signedDistanceMeters = anchorSlotResult.signedDistanceMeters;
    erosionResult.undercutRecessWeight =
        max(erosionResult.undercutRecessWeight,
            max(anchorSlotResult.overhangAlcoveWeight, anchorSlotResult.dissolutionCavityWeight));
    erosionResult.archWallWeight = max(erosionResult.archWallWeight, anchorSlotResult.naturalArchWeight);
    FractureBreakupResult fractureResult = evaluateFractureBreakupFromCache3D(
        grid, hitChartPointMeters, erosionResult.signedDistanceMeters, columnContext, recipe,
        centerCache.centerWarpSample, centerHorizonSample, bandACarvingEnvelope, centerCache.fractureCache,
        float3(0.0, 0.0, 0.0), terrainGradientXZ);
    SurficialMantleResult mantleResult = evaluateSurficialMantleWithSlowModulators3D(
        grid, hitChartPointMeters, fractureResult.signedDistanceMeters, baseSignedDistanceMeters, columnContext, recipe,
        centerHorizonSample, erosionResult, fractureResult, bandACarvingEnvelope, centerCache.mantleSlowModulators,
        float3(0.0, 0.0, 0.0), true, float4(-1.0, 0.0, 0.0, 0.0), hitChartNormalUnit);
    applyVolumetricGeochemicalVeinsAndFissures3D(
        grid, hitChartPointMeters, centerCache.centerWarpSample.stratigraphicDepthBelowReferenceMeters, columnContext,
        centerHorizonSample, hitChartNormalUnit, pixelConeRadiusMeters, anchorSlotResult.naturalRestWeight,
        max(bandACarvingEnvelope, 1.0 - smoothstep(0.45, 1.85, pixelConeRadiusMeters)),
        fractureResult.fractureProximity, mantleResult);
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
