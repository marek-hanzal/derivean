// Multi-layer 3D volumetric cloud raymarcher for the sky compute pass combining Layer 0 (low cumulus/stratocumulus/
// cumulonimbus + anvil + 192x192x32 3D GPU orographic/impulse advection), Layer 1 (mid altocumulus/altostratus),
// HG+Draine Mie phase (#811), 64x64 Terrain-to-Cloud Bounce (#807), and 2-channel Beer Shadow Map (#805).
// Reuses shared setup, step geometry, scattering, taper, and mid-layer helpers with zero code duplication.
// References: Schneider (2017, 2023 Nubis); Wrenninge (2013); Jendersie & d'Eon (2023);
// Warren (2019); Lokovic & Veach (2000); Hillaire (2020) (docs/credits.md).
#pragma once

#include "terrain-bounce/SampleTerrainBounceRadiance.slang"
#include "volumetric-clouds/SampleVolumetricCloudAdvection.slang"
#include "volumetric-clouds/VolumetricCloudMidLayerCore.slang"
#include "volumetric-shadows/SampleVolumetricBeerShadowMap.slang"
#include "world/VolumetricCloudSpanMarch.slang"

VolumetricCloudSample marchMultiLayerLowCloudSingleSpan(
    Sampler3D<half4> cloudShapeVolume, Sampler3D<half4> cloudDetailVolume,
    Sampler2D<half4> terrainBounceRadianceTexture, TerrainBounceSamplingUniforms bounceUniforms,
    Sampler3D<half2> cloudAdvectionDensityVolume, VolumetricCloudAdvectionSamplingUniforms advectionUniforms,
    VolumetricBeerShadowReadBuffer volumetricBeerShadowBuffer, VolumetricCloudRaySetupContext context,
    ActiveCloudSpanState activeSpan, float3 viewDirectionUnit, float3 sunDirectionUnit, float solarLuminosityScale,
    float planetRadiusMeters, float spanEntryMeters, float spanLengthMeters, float spanOffsetBaseMeters,
    VolumetricCloudDualSpanGrid grid, int startStepIndex, int endStepIndex, float priorTransmittance,
    float maximumSurfaceDistanceMeters, bool advectionActive, float windDriftAngleRadians,
    float pixelAngularRadians
) {
    static const int totalStepCount = 36;
    const float inverseThickness = 1.0 / context.cloudThicknessMeters;
    const float inverseSpanMeters = 1.0 / max(spanLengthMeters, 1.0e-3);
    const float spanOffsetLimitMeters = spanOffsetBaseMeters + spanLengthMeters;
    const bool hasActivePlumeShadows =
        loadVolumetricBeerShadowHeaderVector(volumetricBeerShadowBuffer, 9u).w > 0.5;
    VolumetricCloudSpanAccumulator accumulator = initializeVolumetricCloudSpanAccumulator(
        startStepIndex, totalStepCount, grid.stretchRate, context.spans.totalSpanMeters, grid.inverseExponentialSpan
    );

    for (int stepIndex = startStepIndex; stepIndex < endStepIndex; ++stepIndex) {
        float rawStepMeters = 0.0;
        float clampedStartMeters = 0.0;
        float localStepMeters = 0.0;
        bool reachedLimit = false;
        if (!advanceVolumetricCloudSpanStep(
                stepIndex, totalStepCount, grid.stepRatio, context.spans.totalSpanMeters, grid.inverseExponentialSpan,
                spanOffsetBaseMeters, spanOffsetLimitMeters, accumulator, rawStepMeters, clampedStartMeters,
                localStepMeters, reachedLimit)) {
            if (reachedLimit) {
                break;
            }
            continue;
        }
        const VolumetricCloudStepGeometry stepGeometry = evaluateLowCloudStepGeometry(
            context.rayFrame, activeSpan, viewDirectionUnit, context.innerRadiusMeters, inverseThickness,
            inverseSpanMeters, spanEntryMeters, spanOffsetBaseMeters, rawStepMeters, clampedStartMeters,
            localStepMeters, context.ditherFraction, context.hasSurfaceDistanceLimit, maximumSurfaceDistanceMeters,
            pixelAngularRadians
        );
        if (stepGeometry.hitSurfaceLimit) {
            break;
        }
        if (!stepGeometry.valid) {
            continue;
        }
        const float cumulativeTransmittance = priorTransmittance * accumulator.spanTransmittance;
        VolumetricCloudStepState stepState;
        float baseProceduralDensity = 0.0;
        if (activeSpan.hasPossibleClouds) {
            baseProceduralDensity = evaluateVolumetricCloudDensity3D(
                cloudShapeVolume, cloudDetailVolume, stepGeometry.sampleShearedPosition,
                stepGeometry.sampleShearedUpDirection, stepGeometry.sampleMacroField, stepGeometry.heightFraction,
                context.cloudCoverage, context.rayCoverageThreshold, stepGeometry.pixelFootprintMeters, rawStepMeters,
                cumulativeTransmittance >= 0.015, stepState
            );
        } else {
            stepState = makeDefaultVolumetricCloudStepState();
        }
        AdvectedCloudFieldSample advectedSample = (AdvectedCloudFieldSample)0;
        if (advectionActive && stepGeometry.clampedDistanceFromObserver < 28000.0) {
            advectedSample = sampleVolumetricCloudAdvectionAtWorldPosition(
                cloudAdvectionDensityVolume, advectionUniforms, stepGeometry.samplePosition,
                stepGeometry.sampleRadiusMeters - planetRadiusMeters
            );
            if (advectedSample.orographicAndImpulseDensity > 0.004) {
                const float advectedDetailMipLevel = clamp(
                    log2(max(stepGeometry.pixelFootprintMeters * 1.5 / volumetricCloudDetailTexelMeters, 1.0)), 0.0, 5.0
                );
                const float3 advectedDetailCoordinates =
                    mul(cloudDetailRotationMatrix, stepGeometry.sampleShearedPosition) *
                    volumetricCloudDetailInverseRepeatPerMeter;
                const half3 advectedDetailSample =
                    cloudDetailVolume.SampleLevel(advectedDetailCoordinates, advectedDetailMipLevel).rgb;
                const float advectedBillow = float(half(0.75h) * advectedDetailSample.r + half(0.25h) * advectedDetailSample.b);
                advectedSample.orographicAndImpulseDensity *= lerp(0.55, 1.25, advectedBillow);
            }
        }
        const float localDensity = composeAdvectedAndAnvilVolumetricCloudDensity(
            baseProceduralDensity, stepGeometry.sampleMacroField, stepGeometry.heightFraction, context.cloudCoverage,
            advectedSample.orographicAndImpulseDensity, advectedSample.updraftAndCarveSignal
        );
        if (localDensity <= 0.002) {
            continue;
        }
        const float segmentTransmittance = exp(
            -localDensity * context.peakExtinctionPerMeter * stepGeometry.effectiveStepMeters *
            stepGeometry.sampleHorizonFade
        );
        const float segmentWeight = accumulator.spanTransmittance * (1.0 - segmentTransmittance);
        accumulator.weightedDistanceSum += segmentWeight * stepGeometry.actualDistanceFromObserver;
        accumulator.weightSum += segmentWeight;
        if (cumulativeTransmittance >= 0.004) {
            float externalShadowOpticalDepth = context.midGeometry.active
                ? evaluateMidLayerShadowOpticalDepthOntoLowCloud(
                      cloudShapeVolume, stepGeometry.samplePosition, sunDirectionUnit, planetRadiusMeters,
                      context.midGeometry, windDriftAngleRadians, context.unpackedOptics.multiScatterWeight)
                : 0.0;
            if (hasActivePlumeShadows && stepGeometry.clampedDistanceFromObserver < 48000.0) {
                const VolumetricBeerShadowEvaluation beerShadow = evaluateVolumetricBeerShadowAtWorldPosition(
                    volumetricBeerShadowBuffer, stepGeometry.samplePosition, 0.0
                );
                const float estimatedSelfOpticalDepth = localDensity * context.peakExtinctionPerMeter *
                    (0.55 * context.cloudThicknessMeters * (1.0 - stepGeometry.heightFraction));
                externalShadowOpticalDepth = max(
                    externalShadowOpticalDepth, max(beerShadow.opticalDepth - estimatedSelfOpticalDepth, 0.0) * 0.55
                );
            }
            const float localOpticalDepthFromBase = localDensity * context.peakExtinctionPerMeter *
                (stepGeometry.heightFraction * context.cloudThicknessMeters * 0.45);
            const float3 terrainBounceScattering = evaluateTerrainToCloudBounceScattering(
                terrainBounceRadianceTexture, bounceUniforms, stepGeometry.samplePosition, stepGeometry.heightFraction,
                localOpticalDepthFromBase, context.cloudCoverage
            );
            accumulateLowCloudStepScattering(
                cloudShapeVolume, cloudDetailVolume, activeSpan, context.lightingContext, context.unpackedOptics,
                stepGeometry, stepState, sunDirectionUnit, solarLuminosityScale, context.cloudThicknessMeters,
                inverseThickness, context.cloudCoverage, context.rayCoverageThreshold, context.peakExtinctionPerMeter,
                rawStepMeters, localDensity, cumulativeTransmittance, segmentWeight, externalShadowOpticalDepth,
                terrainBounceScattering, accumulator.spanRadiance
            );
        }
        if (finalizeAndTestCloudStepTransmittance(
                segmentTransmittance, priorTransmittance, context.transmittanceEarlyOutThreshold,
                context.nearBrightCelestialDisc, accumulator)) {
            break;
        }
    }

    return finalizeVolumetricCloudSample(
        float3(accumulator.spanRadiance), accumulator.spanTransmittance, accumulator.weightedDistanceSum,
        accumulator.weightSum,
        max(0.0, spanEntryMeters + 0.5 * spanLengthMeters - context.rayFrame.observerProjectionMeters)
    );
}

VolumetricCloudDualCrossingSample evaluateMultiLayerVolumetricClouds3D(
    Sampler3D<half4> cloudShapeVolume, Sampler3D<half4> cloudDetailVolume,
    Sampler2D<half4> terrainBounceRadianceTexture, TerrainBounceSamplingUniforms bounceUniforms,
    Sampler3D<half2> cloudAdvectionDensityVolume, VolumetricCloudAdvectionSamplingUniforms advectionUniforms,
    VolumetricBeerShadowReadBuffer volumetricBeerShadowBuffer,
    float3 viewDirectionUnit, float3 sunDirectionUnit, float solarLuminosityScale,
    float3 moonDirectionUnit, float lunarIrradianceScale,
    float3 observerPositionMeters, float planetRadiusMeters, float densityScaleHeightMeters,
    float solarAngularRadiusRadians, AtmosphericOpticalUniforms optics, float2 clipPositionPixels,
    out VolumetricCloudDualCrossingSample midLayerSampleOut,
    EclipseGeometry eclipseGeometry = (EclipseGeometry)0, bool enableLunarEclipse = false,
    float maximumSurfaceDistanceMeters = -1.0, float lunarEclipseUmbraWeight = 0.0, float cloudWindDriftSeconds = 0.0,
    float temporalDitherPhaseOffset = 0.0, float pixelAngularRadians = 0.0015
) {
    VolumetricCloudDualCrossingSample result;
    result.nearCrossing = makeEmptyVolumetricCloudSample();
    result.farCrossing = result.nearCrossing;
    midLayerSampleOut = result;

    const bool advectionActive = advectionUniforms.verticalMetricsAndActiveFlag.z > 0.5 &&
        advectionUniforms.verticalMetricsAndActiveFlag.w > 1.0e-4;
    const VolumetricCloudRaySetupContext context = prepareVolumetricCloudRaySetupContext(
        viewDirectionUnit, sunDirectionUnit, solarLuminosityScale, moonDirectionUnit, lunarIrradianceScale,
        observerPositionMeters, planetRadiusMeters, densityScaleHeightMeters, optics, clipPositionPixels,
        eclipseGeometry, enableLunarEclipse, maximumSurfaceDistanceMeters, lunarEclipseUmbraWeight, advectionActive,
        temporalDitherPhaseOffset
    );
    if (!context.anyLayerActive) {
        return result;
    }

    const float windDriftAngleRadians =
        computeVolumetricCloudWindDriftAngleRadians(cloudWindDriftSeconds, planetRadiusMeters);
    if (context.lowSpanReachable) {
        static const int stepCount = 36;
        const VolumetricCloudDualSpanGrid grid = buildVolumetricCloudDualSpanGrid(context.spans, stepCount);
        const ActiveCloudSpanState firstSpanState = buildCloudSpanStateForContext(
            context, viewDirectionUnit, sunDirectionUnit, planetRadiusMeters, solarAngularRadiusRadians,
            context.spans.firstEntryMeters, context.spans.firstExitMeters, windDriftAngleRadians
        );
        const bool secondSpanReachable = isSecondCloudSpanReachable(context, maximumSurfaceDistanceMeters);
        if (firstSpanState.hasPossibleClouds || (advectionActive && context.entryDistanceFromObserver < 28000.0)) {
            result.nearCrossing = marchMultiLayerLowCloudSingleSpan(
                cloudShapeVolume, cloudDetailVolume, terrainBounceRadianceTexture, bounceUniforms,
                cloudAdvectionDensityVolume, advectionUniforms, volumetricBeerShadowBuffer, context, firstSpanState,
                viewDirectionUnit, sunDirectionUnit, solarLuminosityScale, planetRadiusMeters,
                context.spans.firstEntryMeters, context.spans.firstSpanMeters, 0.0, grid, 0,
                context.spans.hasSecondSpan ? (grid.splitStepIndex + 1) : stepCount, 1.0, maximumSurfaceDistanceMeters,
                advectionActive, windDriftAngleRadians, pixelAngularRadians
            );
        }
        const float untaperedNearTransmittance = result.nearCrossing.transmittance;
        if (secondSpanReachable && untaperedNearTransmittance >= context.transmittanceEarlyOutThreshold) {
            const ActiveCloudSpanState secondSpanState = buildCloudSpanStateForContext(
                context, viewDirectionUnit, sunDirectionUnit, planetRadiusMeters, solarAngularRadiusRadians,
                context.spans.secondEntryMeters, context.spans.secondExitMeters, windDriftAngleRadians
            );
            if (secondSpanState.hasPossibleClouds) {
                result.farCrossing = marchMultiLayerLowCloudSingleSpan(
                    cloudShapeVolume, cloudDetailVolume, terrainBounceRadianceTexture, bounceUniforms,
                    cloudAdvectionDensityVolume, advectionUniforms, volumetricBeerShadowBuffer, context,
                    secondSpanState, viewDirectionUnit, sunDirectionUnit, solarLuminosityScale, planetRadiusMeters,
                    context.spans.secondEntryMeters, context.spans.secondSpanMeters, context.spans.firstSpanMeters,
                    grid, grid.splitStepIndex, stepCount, untaperedNearTransmittance, maximumSurfaceDistanceMeters,
                    advectionActive, windDriftAngleRadians, pixelAngularRadians
                );
            }
        }
        applyDualCrossingEarlyOutTaper(context.nearBrightCelestialDisc, untaperedNearTransmittance, result);
    }

    float3 midSpanBounceRgb = float3(0.0, 0.0, 0.0);
    if (context.midGeometry.active && bounceUniforms.originChartAndInverseExtentMeters.w > 0.5 &&
        bounceUniforms.chartEastWorldAndBounceScale.w > 1.0e-4) {
        float unusedAlbedoLuminance = 0.0;
        midSpanBounceRgb = sampleTerrainBounceRadianceAtWorldPosition(
            terrainBounceRadianceTexture, bounceUniforms, context.midpointPosition, unusedAlbedoLuminance
        ) * bounceUniforms.chartEastWorldAndBounceScale.w;
    }
    midLayerSampleOut = evaluateMidLayerDualCrossingSample(
        cloudShapeVolume, cloudDetailVolume, midSpanBounceRgb, midSpanBounceRgb, context.rayFrame, context.midGeometry,
        context.lightingContext, context.unpackedOptics, viewDirectionUnit, sunDirectionUnit, context.solarGain,
        planetRadiusMeters, context.cloudBaseAltitudeMeters, densityScaleHeightMeters, solarAngularRadiusRadians,
        context.ditherFraction, maximumSurfaceDistanceMeters, context.nearBrightCelestialDisc,
        context.transmittanceEarlyOutThreshold, result, windDriftAngleRadians, pixelAngularRadians
    );
    return result;
}
