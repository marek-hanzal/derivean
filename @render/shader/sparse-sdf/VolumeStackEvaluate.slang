// Unified GPU VolumeStack evaluator: fast scalar SDF (shared identically by Brick Baking, 144 KB Jolt Collision
// Bubble, and Raymarch secant refinement) plus single-hit full optical surface evaluation into ResolvedSurfaceSample
// shared identically by Band A Sparse SDF (Channel 6) and Band B/C GPU Meshlets (Channel 1).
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

// Smoothly attenuates non-monotonic 3D overhangs/undercuts to 0.0 across [125..148 m] so Band A SDF rays exiting the
// 150 m sphere converge seamlessly onto Band B's exact height/slope surface with zero sky holes or silhouette snaps.
float computeBandACarvingEnvelope(SparseSdfGridUniforms grid, float3 chartPointMeters) {
    const float cutoutRadius = grid.chartUpWorldAndBandACutout.w;
    if (cutoutRadius <= 1.0) {
        return 0.0;
    }
    const float3 deltaObserver = chartPointMeters - grid.observerChartAndElapsedSeconds.xyz;
    const float observerDistanceMeters = length(deltaObserver);
    const float fadeStart = max(cutoutRadius - 10.0, 40.0);
    const float fadeEnd = min(max(grid.chartSouthWorldAndBandAOuter.w - 2.0, fadeStart + 8.0), cutoutRadius + 13.0);
    return 1.0 - smoothstep(fadeStart, fadeEnd, observerDistanceMeters);
}

// Fast scalar-only signed distance evaluation (meters; negative = solid rock/mantle, positive = air).
// Persistent brick baking and Jolt collision bubble pass bandACarvingEnvelope = 1.0 so cached bricks remain 100%
// world-locked and observer-independent; RaymarchSparseSdfVisibility applies dynamic [125..148 m] convergence.
float evaluateVolumeStackSignedDistanceMeters(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                              GpuColumnContextCell columnContext, GpuGeologicalStackRecipe recipe,
                                              GpuColumnStratigraphyRecord stratigraphyRecord, float filterWidthMeters,
                                              float bandACarvingEnvelope) {
    const float solidBedElevationMeters = columnContext.elevationAndWater.x;
    const float slopeGradient = max(columnContext.elevationAndWater.w, 0.0);
    const float inverseSlopeNorm = rsqrt(1.0 + slopeGradient * slopeGradient);
    const float baseSignedDistanceMeters = (chartPointMeters.y - solidBedElevationMeters) * inverseSlopeNorm;

    const float stackWeight = saturate(columnContext.gatesAndExposure.z);
    if (stackWeight <= 1.0e-4 || bandACarvingEnvelope <= 1.0e-4) {
        return baseSignedDistanceMeters;
    }

    const float overhangEnvelope = max(recipe.pass3OverhangAndArch.x, 12.0) +
                                   max(recipe.pass4And5Talus.w, 0.0) +
                                   max(recipe.pass5Cryosphere.y, 0.0) + 6.0;
    if (abs(baseSignedDistanceMeters) > overhangEnvelope) {
        return baseSignedDistanceMeters;
    }

    const StratigraphicWarpSample warpSample =
        evaluateStratigraphicWarp3D(grid, chartPointMeters, columnContext, recipe, filterWidthMeters);
    const StratigraphicHorizonSample horizonSample = evaluateStratigraphicHorizons3D(
        stratigraphyRecord, columnContext, recipe, warpSample.stratigraphicDepthBelowReferenceMeters, filterWidthMeters);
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

// Single-hit full 5-pass optical surface evaluation packing a complete 48-byte Unified Visibility ResolvedSurfaceSample.
ResolvedSurfaceSample evaluateVolumeStackSurfaceSample(
    PlanetSurfaceUniforms surfaceUniforms, SparseSdfGridUniforms grid, float3 hitChartPointMeters,
    float3 hitChartNormalUnit, float3 hitOutwardUnit, float eyeDistanceMeters, float pixelConeRadiusMeters,
    float analyticalScaledCurvature, GpuColumnContextCell columnContext, GpuGeologicalStackRecipe recipe,
    GpuColumnStratigraphyRecord stratigraphyRecord, float filterWidthMeters, float bandACarvingEnvelope,
    uint outputChannelIdentifier = visibilityChannelSparseSignedDistanceField) {
    const float solidBedElevationMeters = columnContext.elevationAndWater.x;
    const float slopeGradient = max(columnContext.elevationAndWater.w, 0.0);
    const float inverseSlopeNorm = rsqrt(1.0 + slopeGradient * slopeGradient);
    const float baseSignedDistanceMeters =
        outputChannelIdentifier == visibilityChannelSparseSignedDistanceField
            ? ((hitChartPointMeters.y - solidBedElevationMeters) * inverseSlopeNorm)
            : 0.0;

    const StratigraphicWarpSample warpSample =
        evaluateStratigraphicWarp3D(grid, hitChartPointMeters, columnContext, recipe, filterWidthMeters);
    const StratigraphicHorizonSample horizonSample = evaluateStratigraphicHorizons3D(
        stratigraphyRecord, columnContext, recipe, warpSample.stratigraphicDepthBelowReferenceMeters, filterWidthMeters);
    const DifferentialErosionResult erosionResult = evaluateDifferentialErosion3D(
        grid, hitChartPointMeters, baseSignedDistanceMeters, columnContext, recipe, warpSample, horizonSample,
        bandACarvingEnvelope);
    const FractureBreakupResult fractureResult = evaluateFractureBreakup3D(
        grid, hitChartPointMeters, erosionResult.signedDistanceMeters, columnContext, recipe, warpSample, horizonSample,
        bandACarvingEnvelope);
    const SurficialMantleResult mantleResult = evaluateSurficialMantle3D(
        grid, hitChartPointMeters, fractureResult.signedDistanceMeters, baseSignedDistanceMeters, columnContext, recipe,
        horizonSample, erosionResult, fractureResult, bandACarvingEnvelope, true);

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

    float4 primarySurfaceWeights = float4(0.0, 0.0, 0.0, 0.0);
    float4 cryosphereAndSandWeights = float4(0.0, 0.0, 0.0, 0.0);
    float4 bedrockLithologyWeights = float4(0.0, 0.0, 0.0, 0.0);
    accumulateSurfaceMatterClassWeights(mantleResult.primaryMatterClass, 1.0 - mantleResult.secondaryMatterBlend,
                                        primarySurfaceWeights, cryosphereAndSandWeights, bedrockLithologyWeights);
    accumulateSurfaceMatterClassWeights(mantleResult.secondaryMatterClass, mantleResult.secondaryMatterBlend,
                                        primarySurfaceWeights, cryosphereAndSandWeights, bedrockLithologyWeights);

    // Analytical ray-cone footprint (zero screen-space ddx/ddy derivatives).
    const float safeConeRadius = max(pixelConeRadiusMeters, 1.0e-3);
    const float normalUpAbs = max(abs(hitChartNormalUnit.y), 0.18);
    const float horizontalFootprintMeters = clamp(safeConeRadius / normalUpAbs, 1.0e-3, 64.0);
    const float verticalFootprintMeters = clamp(safeConeRadius / max(length(hitChartNormalUnit.xz), 0.18), 1.0e-3, 64.0);
    const float isotropicFootprintMeters = clamp(safeConeRadius, 1.0e-3, 64.0);
    const float stratigraphicFootprintMeters = max(verticalFootprintMeters, 1.0e-3);

    const float bakedCreviceOcclusion = saturate(1.0 - 0.32 * fractureResult.fractureProximity -
                                                 0.22 * erosionResult.undercutRecessWeight -
                                                 0.18 * erosionResult.archWallWeight);

    const uint packedTemperature =
        (f32tof16(clamp(temperatureKelvin, 0.0, 65000.0)) & 0xFFFFu) |
        ((uint(round(saturate(moltenPlateFlag) * 255.0)) & 0xFFu) << 16u) |
        ((uint(round(saturate(fractureResult.fractureProximity) * 255.0)) & 0xFFu) << 24u);

    const uint packedWeightsTailAndChannel =
        (uint(round(saturate(primarySurfaceWeights.w) * 255.0)) & 0xFFu) |
        ((uint(round(saturate(cryosphereAndSandWeights.x) * 255.0)) & 0xFFu) << 8u) |
        ((uint(round(saturate(cryosphereAndSandWeights.y) * 255.0)) & 0xFFu) << 16u) |
        ((outputChannelIdentifier & 0xFFu) << 24u);

    ResolvedSurfaceSample sample;
    sample.word0 = uint4(
        packOctahedralUnitNormalSnorm16(worldCurvedNormalUnit),
        packHalf2Words(max(mantleResult.linearAlbedoRgb.xy, float2(0.0, 0.0))),
        packHalf2Words(float2(max(mantleResult.linearAlbedoRgb.z, 0.0), bakedCreviceOcclusion)),
        packUnorm8x4Words(float4(mantleResult.roughness, mantleResult.wetness, horizonSample.stratigraphicBandPhase,
                                 waterContactProximity)));
    sample.word1 = uint4(
        packHalf2Words(float2(horizontalFootprintMeters, verticalFootprintMeters)),
        packHalf2Words(float2(isotropicFootprintMeters, analyticalScaledCurvature)),
        packedTemperature,
        packHalf2Words(float2(warpSample.stratigraphicHeightOffsetMeters, stratigraphicFootprintMeters)));
    sample.word2 = uint4(
        packUnorm8x4Words(bedrockLithologyWeights),
        packUnorm8x4Words(float4(cryosphereAndSandWeights.w, primarySurfaceWeights.y, primarySurfaceWeights.z,
                                 cryosphereAndSandWeights.z)),
        packedWeightsTailAndChannel,
        packSignedVectorAndUnorm8(warpSample.stratigraphicGradientChart, 1.25, warpSample.dipExposure));
    return sample;
}
