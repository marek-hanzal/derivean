// Cohesive unified GPU VolumeStack evaluator (252 lines): fast scalar SDF (shared identically by Brick Baking and 144 KB
// Jolt Collision Bubble), center-cached scalar SDF for Band A 4-tap tetrahedron normals (reusing Pass 1 warp Jacobian,
// Pass 2 horizon bracket, Pass 4 precomputed world joint planes, and Pass 5 slow modulators while keeping Pass 3
// erosion & Pass 5 scree exact), plus single-hit full optical surface evaluation into ResolvedSurfaceSample.
#pragma once

#include "planet-surface/PlanetChartProjectionCommon.slang"
#include "sparse-sdf/VolumeStackMantle.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"

float evaluateLiveModificationDeltaSdf(float currentSdfMeters, float3 chartPointMeters,
                                       GpuLiveModificationDelta delta) {
    const float radiusMeters = max(delta.chartCenterAndRadiusMeters.w, 0.25);
    const float3 offset = chartPointMeters - delta.chartCenterAndRadiusMeters.xyz;
    const float horizontalDistance = length(offset.xz);
    const uint deltaKind = asuint(delta.shapeAndAmplitude.w);
    const float blendMeters = max(delta.shapeAndAmplitude.z, 0.15);

    if (deltaKind == 1u) {
        const float verticalScale = max(abs(delta.shapeAndAmplitude.x), 0.25);
        const float3 normalizedOffset = float3(offset.x / radiusMeters, offset.y / verticalScale, offset.z / radiusMeters);
        const float cavitySdf = (length(normalizedOffset) - 1.0) * min(radiusMeters, verticalScale);
        return polynomialSmoothMax(currentSdfMeters, -cavitySdf, blendMeters);
    }
    if (deltaKind == 2u) {
        const float verticalScale = max(abs(delta.shapeAndAmplitude.x), 0.25);
        const float3 normalizedOffset = float3(offset.x / radiusMeters, offset.y / verticalScale, offset.z / radiusMeters);
        const float moundSdf = (length(normalizedOffset) - 1.0) * min(radiusMeters, verticalScale);
        return polynomialSmoothMin(currentSdfMeters, moundSdf, blendMeters);
    }
    if (deltaKind == 3u) {
        const float normalizedRadius = horizontalDistance / radiusMeters;
        if (normalizedRadius > 1.75) {
            return currentSdfMeters;
        }
        const float bowlDepth = max(delta.shapeAndAmplitude.x, 0.0) * saturate(1.0 - normalizedRadius * normalizedRadius);
        const float rimRing = max(delta.shapeAndAmplitude.y, 0.0) *
                              exp(-pow((normalizedRadius - 1.06) / 0.22, 2.0));
        return currentSdfMeters + bowlDepth - rimRing;
    }
    return currentSdfMeters;
}

bool tryComputeVolumeStackBaseDistanceAndGate(float3 chartPointMeters, GpuColumnContextCell columnContext,
                                              GpuGeologicalStackRecipe recipe, float bandACarvingEnvelope,
                                              out float baseSignedDistanceMetersOut, out float stackWeightOut) {
    const float solidBedElevationMeters = columnContext.elevationAndWater.x;
    const float slopeGradient = max(columnContext.elevationAndWater.w, 0.0);
    baseSignedDistanceMetersOut =
        (chartPointMeters.y - solidBedElevationMeters) * rsqrt(1.0 + slopeGradient * slopeGradient);
    stackWeightOut = saturate(columnContext.gatesAndExposure.z);
    if (stackWeightOut <= 1.0e-4 || bandACarvingEnvelope <= 1.0e-4) {
        return false;
    }
    const float overhangEnvelope = max(recipe.pass3OverhangAndArch.x, 12.0) + max(recipe.pass4And5Talus.w, 0.0) +
                                   max(recipe.pass5Cryosphere.y, 0.0) + 6.0;
    return abs(baseSignedDistanceMetersOut) <= overhangEnvelope;
}

// Fast scalar-only signed distance evaluation (meters; negative = solid rock/mantle, positive = air).
// Persistent brick baking and Jolt collision bubble pass bandACarvingEnvelope = 1.0 so cached bricks remain 100%
// world-locked and observer-independent; Band A raymarch/resolve applies dynamic [125..148 m] convergence.
float evaluateVolumeStackSignedDistanceMeters(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                              GpuColumnContextCell columnContext, GpuGeologicalStackRecipe recipe,
                                              VolumeStackStratigraphyBuffer stratigraphyRecords, uint stratigraphyIndex,
                                              float filterWidthMeters, float bandACarvingEnvelope) {
    float baseSignedDistanceMeters = 0.0;
    float stackWeight = 0.0;
    if (!tryComputeVolumeStackBaseDistanceAndGate(chartPointMeters, columnContext, recipe, bandACarvingEnvelope,
                                                  baseSignedDistanceMeters, stackWeight)) {
        return baseSignedDistanceMeters;
    }

    const StratigraphicWarpSample warpSample =
        evaluateStratigraphicWarp3D(grid, chartPointMeters, columnContext, recipe, filterWidthMeters);
    const StratigraphicHorizonSample horizonSample = evaluateStratigraphicHorizons3D(
        stratigraphyRecords, stratigraphyIndex, columnContext, recipe,
        warpSample.stratigraphicDepthBelowReferenceMeters, filterWidthMeters, false);
    const DifferentialErosionResult erosionResult = evaluateDifferentialErosion3D(
        grid, chartPointMeters, baseSignedDistanceMeters, columnContext, recipe, warpSample, horizonSample,
        bandACarvingEnvelope);
    const FractureBreakupResult fractureResult = evaluateFractureBreakup3D(
        grid, chartPointMeters, erosionResult.signedDistanceMeters, columnContext, recipe, warpSample, horizonSample,
        bandACarvingEnvelope);
    const SurficialMantleResult mantleResult = evaluateSurficialMantle3D(
        grid, chartPointMeters, fractureResult.signedDistanceMeters, baseSignedDistanceMeters, columnContext, recipe,
        horizonSample, erosionResult, fractureResult, bandACarvingEnvelope, false);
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
    cache.fractureCache =
        prepareFractureCenterCache3D(grid, hitChartPointMeters, recipe, cache.centerWarpSample, true);
    cache.mantleSlowModulators = evaluateSurficialMantleSlowModulators3D(
        grid, hitChartPointMeters, columnContext, recipe, max(bandACarvingEnvelope, 1.0), true);
    return cache;
}

float evaluateVolumeStackSignedDistanceFromCenterCache(
    SparseSdfGridUniforms grid, float3 chartPointMeters, float3 offsetFromCenterMeters,
    VolumeStackTetrahedronCache centerCache, GpuColumnContextCell columnContext, GpuGeologicalStackRecipe recipe,
    VolumeStackStratigraphyBuffer stratigraphyRecords, uint stratigraphyIndex, float filterWidthMeters,
    float bandACarvingEnvelope) {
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
        grid, chartPointMeters, baseSignedDistanceMeters, columnContext, recipe, warpSample, horizonSample, 1.0);
    const FractureBreakupResult fractureResult = evaluateFractureBreakupFromCache3D(
        grid, erosionResult.signedDistanceMeters, columnContext, recipe, warpSample, horizonSample, 1.0,
        centerCache.fractureCache, offsetFromCenterMeters);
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
    out float centerSignedDistanceMetersOut, uint outputChannelIdentifier) {
    const float solidBedElevationMeters = columnContext.elevationAndWater.x;
    const float slopeGradient = max(columnContext.elevationAndWater.w, 0.0);
    const float inverseSlopeNorm = rsqrt(1.0 + slopeGradient * slopeGradient);
    const float baseSignedDistanceMeters =
        outputChannelIdentifier == visibilityChannelSparseSignedDistanceField
            ? ((hitChartPointMeters.y - solidBedElevationMeters) * inverseSlopeNorm)
            : 0.0;

    const DifferentialErosionResult erosionResult = evaluateDifferentialErosion3D(
        grid, hitChartPointMeters, baseSignedDistanceMeters, columnContext, recipe, centerCache.centerWarpSample,
        centerHorizonSample, bandACarvingEnvelope);
    const FractureBreakupResult fractureResult = evaluateFractureBreakupFromCache3D(
        grid, erosionResult.signedDistanceMeters, columnContext, recipe, centerCache.centerWarpSample,
        centerHorizonSample, bandACarvingEnvelope, centerCache.fractureCache, float3(0.0, 0.0, 0.0));
    const SurficialMantleResult mantleResult = evaluateSurficialMantleWithSlowModulators3D(
        grid, hitChartPointMeters, fractureResult.signedDistanceMeters, baseSignedDistanceMeters, columnContext, recipe,
        centerHorizonSample, erosionResult, fractureResult, bandACarvingEnvelope, centerCache.mantleSlowModulators,
        float3(0.0, 0.0, 0.0), true);
    centerSignedDistanceMetersOut =
        lerp(baseSignedDistanceMeters, mantleResult.signedDistanceMeters, saturate(columnContext.gatesAndExposure.z));

    const uint columnFlags = (columnContext.packedMetadata >> 24u) & 0xFFu;
    const float moltenPlateFlag = (columnFlags & sparseSdfColumnFlagMoltenPlate) != 0u ? 1.0 : 0.0;
    const float temperatureKelvin = max(
        columnContext.tectonicAndClimate.z - 0.0065 * (hitChartPointMeters.y - columnContext.elevationAndWater.y), 50.0);

    float waterContactProximity = 0.0;
    if ((columnFlags & sparseSdfColumnFlagHasWater) != 0u && moltenPlateFlag < 0.5 &&
        temperatureKelvin >= 272.5 && mantleResult.snowIceCover < 0.65) {
        const float heightAboveWater = max(hitChartPointMeters.y - columnContext.elevationAndWater.z, 0.0);
        waterContactProximity = saturate(1.0 - heightAboveWater / 6.0);
    }

    const float3 eastTangentUnit = normalize(float3(1.0, 0.0, 0.0) - hitOutwardUnit * hitOutwardUnit.x);
    const float3 southTangentUnit = normalize(cross(eastTangentUnit, hitOutwardUnit));
    const float3 worldCurvedNormalUnit = normalize(
        hitChartNormalUnit.x * eastTangentUnit +
        hitChartNormalUnit.y * hitOutwardUnit +
        hitChartNormalUnit.z * southTangentUnit);

    // Analytical ray-cone footprint (zero screen-space ddx/ddy derivatives).
    const float safeConeRadius = max(pixelConeRadiusMeters, 1.0e-3);
    const float normalUpAbs = max(abs(hitChartNormalUnit.y), 0.18);
    const float horizontalFootprintMeters = clamp(safeConeRadius / normalUpAbs, 1.0e-3, 64.0);
    const float verticalFootprintMeters = clamp(safeConeRadius / max(length(hitChartNormalUnit.xz), 0.18), 1.0e-3, 64.0);

    const float bakedCreviceOcclusion = saturate(1.0 - 0.32 * fractureResult.fractureProximity -
                                                 0.22 * erosionResult.undercutRecessWeight -
                                                 0.18 * erosionResult.archWallWeight);

    const uint packedMatterClasses =
        (mantleResult.primaryMatterClass & 0xFu) |
        ((mantleResult.secondaryMatterClass & 0xFu) << 4u) |
        ((uint(round(saturate(mantleResult.secondaryMatterBlend) * 255.0)) & 0xFFu) << 8u);

    ResolvedSurfaceSample sample;
    sample.word0 = uint4(
        packOctahedralUnitNormalSnorm16(worldCurvedNormalUnit),
        packGamma2AlbedoAndOcclusionUnorm8x4(mantleResult.linearAlbedoRgb, bakedCreviceOcclusion),
        packUnorm8x4Words(float4(mantleResult.roughness, mantleResult.wetness,
                                 centerHorizonSample.stratigraphicBandPhase, waterContactProximity)),
        packResolvedSampleTemperatureAndChannel(temperatureKelvin, fractureResult.fractureProximity,
                                                moltenPlateFlag > 0.5, outputChannelIdentifier));
    sample.word1 = uint4(
        packHalf2Words(float2(horizontalFootprintMeters, verticalFootprintMeters)),
        packHalf2Words(float2(centerCache.centerWarpSample.stratigraphicHeightOffsetMeters, analyticalScaledCurvature)),
        packedMatterClasses,
        packSignedVectorAndUnorm8(centerCache.centerWarpSample.stratigraphicGradientChart, 1.25,
                                  centerCache.centerWarpSample.dipExposure));
    return sample;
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
    cache.fractureCache =
        prepareFractureCenterCache3D(grid, hitChartPointMeters, recipe, cache.centerWarpSample, false);
    cache.mantleSlowModulators = evaluateSurficialMantleSlowModulators3D(
        grid, hitChartPointMeters, columnContext, recipe, bandACarvingEnvelope, false);
    return evaluateVolumeStackSurfaceSampleFromCenterCache(
        grid, hitChartPointMeters, hitChartNormalUnit, hitOutwardUnit, pixelConeRadiusMeters, analyticalScaledCurvature,
        columnContext, recipe, cache, horizonSample, bandACarvingEnvelope, centerSignedDistanceMetersOut,
        outputChannelIdentifier);
}
