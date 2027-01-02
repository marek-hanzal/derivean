// Cohesive shared 3D volumetric cloud ray setup, exponential dual-span step geometry, scattering & transmittance
// accumulation, and terrain-ray single-span marcher (471 lines; reused identically by VolumetricCloudRaymarch and
// VolumetricCloudMultiLayerRaymarch with zero code duplication).
// References: Wrenninge (2012, 2013); Hoskins (2014); Schneider & Vos (2015) (docs/credits.md).
#pragma once

#include "volumetric-clouds/VolumetricCloudMidLayerCore.slang"
#include "world/PlanetaryRayGeometry.slang"
#include "world/VolumetricCloudLightMarch.slang"

struct VolumetricCloudStepGeometry {
    bool valid;
    bool hitSurfaceLimit;
    float effectiveStepMeters;
    float actualDistanceFromObserver;
    float clampedDistanceFromObserver;
    float sampleHorizonFade;
    float3 samplePosition;
    float sampleRadiusMeters;
    float3 sampleUpDirection;
    float heightFraction;
    float pixelFootprintMeters;
    float spanFraction;
    float2 interpolatedShearRotation;
    float3 sampleShearedPosition;
    float3 sampleShearedUpDirection;
    float sampleMacroField;
};

struct VolumetricCloudDualSpanGrid {
    float stretchRate;
    float exponentialSpan;
    float inverseExponentialSpan;
    float stepRatio;
    int splitStepIndex;
};

struct VolumetricCloudRaySetupContext {
    bool anyLayerActive;
    bool lowSpanReachable;
    bool hasSurfaceDistanceLimit;
    float cloudBaseAltitudeMeters;
    float cloudThicknessMeters;
    float cloudCoverage;
    float peakExtinctionPerMeter;
    float innerRadiusMeters;
    float entryDistanceFromObserver;
    float safeScaleHeightMeters;
    float inverseScaleHeight;
    float inverseMieScaleHeight;
    float atmosphereRadiusMeters;
    float rayCoverageThreshold;
    float ditherFraction;
    float3 midpointPosition;
    float solarGain;
    bool nearBrightCelestialDisc;
    float transmittanceEarlyOutThreshold;
    PlanetaryRayFrame rayFrame;
    ConcentricShellRaySpans spans;
    MidLayerCloudShellGeometry midGeometry;
    UnpackedAtmosphericOptics unpackedOptics;
    VolumetricCloudLightingContext lightingContext;
};

struct VolumetricCloudSpanAccumulator {
    float exponentialEdge;
    float offsetStartMeters;
    float spanTransmittance;
    half3 spanRadiance;
    float weightedDistanceSum;
    float weightSum;
};

bool isViewNearBrightCelestialDisc(
    float3 viewDirectionUnit, float3 sunDirectionUnit, VolumetricCloudLightingContext lightingContext
) {
    return (dot(viewDirectionUnit, sunDirectionUnit) > 0.996) ||
        (lightingContext.hasMoon && dot(viewDirectionUnit, lightingContext.normalizedMoonDirection) > 0.996);
}

VolumetricCloudDualSpanGrid buildVolumetricCloudDualSpanGrid(ConcentricShellRaySpans spans, int stepCount) {
    VolumetricCloudDualSpanGrid grid;
    grid.stretchRate = clamp(spans.totalSpanMeters / 16000.0, 0.01, 2.75);
    grid.exponentialSpan = exp(grid.stretchRate) - 1.0;
    grid.inverseExponentialSpan = 1.0 / grid.exponentialSpan;
    grid.stepRatio = exp(grid.stretchRate / float(stepCount));
    grid.splitStepIndex = stepCount;
    if (spans.hasSecondSpan) {
        const float firstSpanFraction = saturate(spans.firstSpanMeters / max(spans.totalSpanMeters, 1.0e-3));
        const float splitStepContinuous =
            (log(1.0 + firstSpanFraction * grid.exponentialSpan) / grid.stretchRate) * float(stepCount);
        grid.splitStepIndex = clamp(int(floor(splitStepContinuous)), 0, stepCount - 1);
    }
    return grid;
}

VolumetricCloudRaySetupContext prepareVolumetricCloudRaySetupContext(
    float3 viewDirectionUnit, float3 sunDirectionUnit, float solarLuminosityScale, float3 moonDirectionUnit,
    float lunarIrradianceScale, float3 observerPositionMeters, float planetRadiusMeters, float densityScaleHeightMeters,
    AtmosphericOpticalUniforms optics, float2 clipPositionPixels, EclipseGeometry eclipseGeometry,
    bool enableLunarEclipse, float maximumSurfaceDistanceMeters, float lunarEclipseUmbraWeight, bool advectionActive,
    float temporalDitherPhaseOffset = 0.0
) {
    VolumetricCloudRaySetupContext context = (VolumetricCloudRaySetupContext)0;
    context.cloudBaseAltitudeMeters = optics.cloudDeckAltitudeCoverageAndExtinction.x;
    context.cloudThicknessMeters = optics.cloudDeckAltitudeCoverageAndExtinction.y;
    context.cloudCoverage = saturate(optics.cloudDeckAltitudeCoverageAndExtinction.z);
    context.peakExtinctionPerMeter =
        max(optics.cloudDeckAltitudeCoverageAndExtinction.w, 0.0) * smoothstep(0.0, 0.05, context.cloudCoverage);
    if ((context.cloudCoverage <= 1.0e-4 && !advectionActive) || context.cloudThicknessMeters <= 1.0 ||
        context.peakExtinctionPerMeter <= 1.0e-8) {
        return context;
    }

    context.rayFrame = buildPlanetaryRayFrame(observerPositionMeters, viewDirectionUnit);
    context.innerRadiusMeters = planetRadiusMeters + context.cloudBaseAltitudeMeters;
    context.hasSurfaceDistanceLimit = maximumSurfaceDistanceMeters >= 0.0;
    context.spans = intersectBoundedConcentricSphereShell(
        context.rayFrame, planetRadiusMeters, context.innerRadiusMeters,
        context.innerRadiusMeters + context.cloudThicknessMeters, 460000.0
    );
    context.midGeometry = resolveMidLayerCloudShellGeometry(optics);
    context.entryDistanceFromObserver =
        max(0.0, context.spans.firstEntryMeters - context.rayFrame.observerProjectionMeters);
    context.lowSpanReachable = context.spans.valid && context.entryDistanceFromObserver < 460000.0 &&
        (!context.hasSurfaceDistanceLimit || context.entryDistanceFromObserver < maximumSurfaceDistanceMeters);
    if (!context.lowSpanReachable && !context.midGeometry.active) {
        return context;
    }

    context.anyLayerActive = true;
    context.safeScaleHeightMeters = max(densityScaleHeightMeters, 1.0);
    context.inverseScaleHeight = 1.0 / context.safeScaleHeightMeters;
    context.atmosphereRadiusMeters = planetRadiusMeters + atmosphereTopInScaleHeights * context.safeScaleHeightMeters;
    context.unpackedOptics = unpackAtmosphericOptics(optics);
    context.inverseMieScaleHeight = context.inverseScaleHeight / context.unpackedOptics.mieScaleHeightRatio;
    context.rayCoverageThreshold = evaluateCloudCoverageThreshold(context.cloudCoverage);
    // Pre-baked panorama caches pass negative coordinates to request deterministic midpoint integration (0.5)
    // rather than baking high-frequency screen-space dither noise into bilinearly sampled texels.
    context.ditherFraction = (clipPositionPixels.x < 0.0)
        ? 0.5
        : frac(evaluateIsotropicCloudDither(clipPositionPixels) + temporalDitherPhaseOffset);

    context.midpointPosition = observerPositionMeters + viewDirectionUnit * 4000.0;
    float midpointRadiusMeters = length(context.midpointPosition);
    float midpointDistanceFromObserver = 4000.0;
    if (context.lowSpanReachable) {
        evaluateConcentricShellSpanMidpoint(
            context.rayFrame, context.spans, viewDirectionUnit, context.midpointPosition, midpointRadiusMeters,
            midpointDistanceFromObserver
        );
    }
    const float lunarSolarVisibility = solarLuminosityScale > 0.0
        ? evaluateLunarSolarVisibilityAtMeters(
              context.midpointPosition, planetRadiusMeters, eclipseGeometry, enableLunarEclipse)
        : 1.0;
    context.solarGain = solarLuminosityScale * lunarSolarVisibility;
    context.lightingContext = prepareVolumetricCloudLightingContext(
        context.midpointPosition, midpointRadiusMeters, planetRadiusMeters, context.inverseScaleHeight,
        context.inverseMieScaleHeight, viewDirectionUnit, sunDirectionUnit, moonDirectionUnit, lunarIrradianceScale,
        lunarSolarVisibility, optics, context.unpackedOptics, lunarEclipseUmbraWeight
    );
    context.nearBrightCelestialDisc =
        isViewNearBrightCelestialDisc(viewDirectionUnit, sunDirectionUnit, context.lightingContext);
    context.transmittanceEarlyOutThreshold = context.nearBrightCelestialDisc ? 1.0e-7 : 0.005;
    return context;
}

ActiveCloudSpanState buildCloudSpanStateForContext(
    VolumetricCloudRaySetupContext context, float3 viewDirectionUnit, float3 sunDirectionUnit, float planetRadiusMeters,
    float solarAngularRadiusRadians, float spanEntryMeters, float spanExitMeters, float windDriftAngleRadians = 0.0
) {
    return buildActiveCloudSpanState(
        context.rayFrame.closestPointMeters, viewDirectionUnit, spanEntryMeters, spanExitMeters, planetRadiusMeters,
        context.rayCoverageThreshold, context.solarGain, sunDirectionUnit, solarAngularRadiusRadians,
        context.atmosphereRadiusMeters, context.safeScaleHeightMeters, context.inverseScaleHeight,
        context.inverseMieScaleHeight, context.unpackedOptics, windDriftAngleRadians
    );
}

bool isSecondCloudSpanReachable(VolumetricCloudRaySetupContext context, float maximumSurfaceDistanceMeters) {
    return context.spans.hasSecondSpan &&
        (!context.hasSurfaceDistanceLimit ||
         max(0.0, context.spans.secondEntryMeters - context.rayFrame.observerProjectionMeters) <
             maximumSurfaceDistanceMeters);
}

VolumetricCloudSpanAccumulator initializeVolumetricCloudSpanAccumulator(
    int startStepIndex, int totalStepCount, float stretchRate, float totalSpanMeters, float inverseExponentialSpan
) {
    VolumetricCloudSpanAccumulator accumulator;
    accumulator.exponentialEdge =
        startStepIndex > 0 ? exp(stretchRate * (float(startStepIndex) / float(totalStepCount))) : 1.0;
    accumulator.offsetStartMeters = startStepIndex > 0
        ? (totalSpanMeters * (accumulator.exponentialEdge - 1.0) * inverseExponentialSpan)
        : 0.0;
    accumulator.spanTransmittance = 1.0;
    accumulator.spanRadiance = half3(0.0h, 0.0h, 0.0h);
    accumulator.weightedDistanceSum = 0.0;
    accumulator.weightSum = 0.0;
    return accumulator;
}

bool advanceVolumetricCloudSpanStep(
    int stepIndex, int totalStepCount, float stepRatio, float totalSpanMeters, float inverseExponentialSpan,
    float spanOffsetBaseMeters, float spanOffsetLimitMeters, inout VolumetricCloudSpanAccumulator accumulatorInOut,
    out float rawStepMetersOut, out float clampedStartMetersOut, out float localStepMetersOut, out bool reachedLimitOut
) {
    accumulatorInOut.exponentialEdge *= stepRatio;
    const float rawOffsetStartMeters = accumulatorInOut.offsetStartMeters;
    const float rawOffsetEndMeters = (stepIndex == totalStepCount - 1)
        ? totalSpanMeters
        : (totalSpanMeters * (accumulatorInOut.exponentialEdge - 1.0) * inverseExponentialSpan);
    accumulatorInOut.offsetStartMeters = rawOffsetEndMeters;
    rawStepMetersOut = max(0.0, rawOffsetEndMeters - rawOffsetStartMeters);
    clampedStartMetersOut = max(rawOffsetStartMeters, spanOffsetBaseMeters);
    localStepMetersOut = min(rawOffsetEndMeters, spanOffsetLimitMeters) - clampedStartMetersOut;
    reachedLimitOut = rawOffsetStartMeters >= spanOffsetLimitMeters;
    return localStepMetersOut > 1.0e-3;
}

bool finalizeAndTestCloudStepTransmittance(
    float segmentTransmittance, float priorTransmittance, float transmittanceEarlyOutThreshold,
    bool nearBrightCelestialDisc, inout VolumetricCloudSpanAccumulator accumulatorInOut
) {
    accumulatorInOut.spanTransmittance *= segmentTransmittance;
    if (priorTransmittance * accumulatorInOut.spanTransmittance < transmittanceEarlyOutThreshold) {
        if (!nearBrightCelestialDisc &&
            ((accumulatorInOut.weightSum > 1.0e-4) || (accumulatorInOut.spanTransmittance < 0.9999))) {
            accumulatorInOut.spanTransmittance = 0.0;
        }
        return true;
    }
    return false;
}

void applyDualCrossingEarlyOutTaper(
    bool nearBrightCelestialDisc, float untaperedNearTransmittance, inout VolumetricCloudDualCrossingSample resultInOut
) {
    if (nearBrightCelestialDisc) {
        return;
    }
    if (resultInOut.farCrossing.hitCloudDeck) {
        if (resultInOut.farCrossing.transmittance > 0.0) {
            const float untaperedTotalTransmittance =
                untaperedNearTransmittance * resultInOut.farCrossing.transmittance;
            resultInOut.farCrossing.transmittance *= smoothstep(0.005, 0.012, untaperedTotalTransmittance);
        }
    } else if (resultInOut.nearCrossing.hitCloudDeck && resultInOut.nearCrossing.transmittance > 0.0) {
        resultInOut.nearCrossing.transmittance *= smoothstep(0.005, 0.012, untaperedNearTransmittance);
    }
}

VolumetricCloudStepGeometry evaluateLowCloudStepGeometry(
    PlanetaryRayFrame rayFrame, ActiveCloudSpanState activeSpan, float3 viewDirectionUnit, float innerRadiusMeters,
    float inverseThickness, float inverseSpanMeters, float spanEntryMeters, float spanOffsetBaseMeters,
    float rawStepMeters, float clampedStartMeters, float localStepMeters, float ditherFraction,
    bool hasSurfaceDistanceLimit, float maximumSurfaceDistanceMeters, float pixelAngularRadians = 0.0015
) {
    VolumetricCloudStepGeometry stepGeometry = (VolumetricCloudStepGeometry)0;
    const float stepStartRayMeters = spanEntryMeters + (clampedStartMeters - spanOffsetBaseMeters);
    const float approximateDistanceMeters =
        max(1.0, (stepStartRayMeters + 0.5 * localStepMeters) - rayFrame.observerProjectionMeters);
    // Full stratified step jitter on near/mid spans completely eliminates horizontal wood-grain shell slicing when
    // looking into the low Sun (where forward Mie silver lining amplifies any residual step periodicity), smoothly
    // tapering toward zero past 45 km so far horizon clouds stay noise-free.
    const float ditherAmplitude = 0.85 * (1.0 - smoothstep(45000.0, 115000.0, approximateDistanceMeters));
    const float localDitherFraction = 0.5 + ditherAmplitude * (ditherFraction - 0.5);

    float effectiveStepMeters = localStepMeters;
    float sampleRayMeters = stepStartRayMeters + localDitherFraction * localStepMeters;
    if (hasSurfaceDistanceLimit) {
        const float2 clippedStep = evaluateConcentricShellSurfaceClippedStep(
            stepStartRayMeters, rayFrame.observerProjectionMeters, localStepMeters, localDitherFraction,
            maximumSurfaceDistanceMeters
        );
        if (clippedStep.x <= 0.0) {
            stepGeometry.hitSurfaceLimit = true;
            return stepGeometry;
        }
        effectiveStepMeters = clippedStep.x;
        sampleRayMeters = clippedStep.y;
    }
    const float actualDistanceFromObserver = max(0.0, sampleRayMeters - rayFrame.observerProjectionMeters);
    const float clampedDistanceFromObserver = max(1.0, actualDistanceFromObserver);
    const float sampleHorizonFade = 1.0 - smoothstep(240000.0, 460000.0, clampedDistanceFromObserver);
    if (sampleHorizonFade <= 1.0e-4) {
        return stepGeometry;
    }
    const float3 samplePosition = rayFrame.closestPointMeters + viewDirectionUnit * sampleRayMeters;
    const float sampleRadiusMeters = length(samplePosition);
    const float3 sampleUpDirection = samplePosition / max(sampleRadiusMeters, 1.0);
    const float spanFraction = saturate((sampleRayMeters - spanEntryMeters) * inverseSpanMeters);
    const float2 interpolatedShearRotation =
        normalize(lerp(activeSpan.startShearRotation, activeSpan.endShearRotation, spanFraction));

    stepGeometry.valid = true;
    stepGeometry.effectiveStepMeters = effectiveStepMeters;
    stepGeometry.actualDistanceFromObserver = actualDistanceFromObserver;
    stepGeometry.clampedDistanceFromObserver = clampedDistanceFromObserver;
    stepGeometry.sampleHorizonFade = sampleHorizonFade;
    stepGeometry.samplePosition = samplePosition;
    stepGeometry.sampleRadiusMeters = sampleRadiusMeters;
    stepGeometry.sampleUpDirection = sampleUpDirection;
    stepGeometry.heightFraction = saturate((sampleRadiusMeters - innerRadiusMeters) * inverseThickness);
    stepGeometry.pixelFootprintMeters = clampedDistanceFromObserver * pixelAngularRadians;
    stepGeometry.spanFraction = spanFraction;
    stepGeometry.interpolatedShearRotation = interpolatedShearRotation;
    stepGeometry.sampleShearedPosition =
        rotateDirectionAroundSpinAxis(samplePosition, interpolatedShearRotation.x, interpolatedShearRotation.y);
    stepGeometry.sampleShearedUpDirection =
        rotateDirectionAroundSpinAxis(sampleUpDirection, interpolatedShearRotation.x, interpolatedShearRotation.y);
    stepGeometry.sampleMacroField = spanFraction < 0.5
        ? lerp(activeSpan.macroStart, activeSpan.macroMidpoint, spanFraction * 2.0)
        : lerp(activeSpan.macroMidpoint, activeSpan.macroEnd, (spanFraction - 0.5) * 2.0);
    return stepGeometry;
}

void accumulateLowCloudStepScattering(
    Sampler3D<half4> cloudShapeVolume, Sampler3D<half4> cloudDetailVolume, ActiveCloudSpanState activeSpan,
    VolumetricCloudLightingContext lightingContext, UnpackedAtmosphericOptics unpackedOptics,
    VolumetricCloudStepGeometry stepGeometry, VolumetricCloudStepState stepState, float3 sunDirectionUnit,
    float solarLuminosityScale, float cloudThicknessMeters, float inverseThickness, float cloudCoverage,
    float rayCoverageThreshold, float peakExtinctionPerMeter, float rawStepMeters, float localDensity,
    float cumulativeTransmittance, float segmentWeight, float externalShadowOpticalDepth,
    float3 terrainBounceScatteringRgb, inout half3 spanRadianceInOut
) {
    const float3 stepDirectSunlight = stepGeometry.spanFraction < 0.5
        ? lerp(activeSpan.startSunlight, activeSpan.midpointSunlight, stepGeometry.spanFraction * 2.0)
        : lerp(activeSpan.midpointSunlight, activeSpan.endSunlight, (stepGeometry.spanFraction - 0.5) * 2.0);
    const float stepSunEnergy = max(stepDirectSunlight.x, max(stepDirectSunlight.y, stepDirectSunlight.z));
    const half undersideShadowRelief = lerp(
        half(1.0h),
        lerp(half(0.45h), half(1.0h), smoothstep(half(0.0h), half(0.35h), half(stepGeometry.heightFraction))),
        lightingContext.lowSunUndersideFactor);

    half3 directCloudScattering = half3(0.0h, 0.0h, 0.0h);
    if (stepSunEnergy > 1.0e-5) {
        directCloudScattering += evaluateVolumetricCloudSolarScattering(
            cloudShapeVolume, cloudDetailVolume, stepGeometry.sampleShearedPosition,
            stepGeometry.sampleShearedUpDirection, stepGeometry.sampleUpDirection, sunDirectionUnit,
            stepGeometry.interpolatedShearRotation.x, stepGeometry.interpolatedShearRotation.y,
            stepGeometry.sampleMacroField, stepGeometry.heightFraction, localDensity, cloudThicknessMeters,
            inverseThickness, cloudCoverage, rayCoverageThreshold, peakExtinctionPerMeter,
            stepGeometry.pixelFootprintMeters, rawStepMeters, stepState, cumulativeTransmittance, undersideShadowRelief,
            lightingContext.powderStrength, lightingContext.sunWrenningePhases, stepDirectSunlight,
            unpackedOptics.multiScatterWeight, externalShadowOpticalDepth
        );
    }
    if (lightingContext.enableMoonlitClouds && stepSunEnergy < 0.08) {
        directCloudScattering += evaluateVolumetricCloudLunarScattering(
            cloudShapeVolume, stepGeometry.sampleShearedPosition, stepGeometry.sampleShearedUpDirection,
            stepGeometry.sampleUpDirection, lightingContext.normalizedMoonDirection,
            stepGeometry.interpolatedShearRotation.x, stepGeometry.interpolatedShearRotation.y,
            stepGeometry.sampleMacroField, stepGeometry.heightFraction, localDensity, cloudThicknessMeters,
            inverseThickness, cloudCoverage, rayCoverageThreshold, peakExtinctionPerMeter,
            stepGeometry.pixelFootprintMeters, rawStepMeters, stepState, lightingContext.moonWrenningePhases,
            lightingContext.effectiveLunarGain, stepSunEnergy, lightingContext.effectiveLunarCloudTint
        );
    }
    const float3 baseDiffuseAndThermal = evaluateVolumetricCloudDiffuseAndThermalScattering(
        unpackedOptics.multiScatterTint, lightingContext.cloudTopDownPenetration,
        lightingContext.cloudTwilightWarmth, unpackedOptics.multiScatterWeight, lightingContext.diffuseSolarVisibility,
        solarLuminosityScale, stepGeometry.heightFraction, lightingContext.hasThermalUnderglow,
        unpackedOptics.lowerThermalRadiance, externalShadowOpticalDepth
    );
    const half3 diffuseBounceAndThermal =
        clampLinearRadianceToSafeHalf3(baseDiffuseAndThermal + terrainBounceScatteringRgb);
    const half3 safeCap = half3(half(maximumSafeHalfFloatRadiance), half(maximumSafeHalfFloatRadiance),
                                half(maximumSafeHalfFloatRadiance));
    const half3 localScattering = min(directCloudScattering + diffuseBounceAndThermal, safeCap);
    spanRadianceInOut = min(spanRadianceInOut + half(segmentWeight) * (lightingContext.cloudAlbedo * localScattering), safeCap);
}

VolumetricCloudSample marchVolumetricCloudSingleSpan(
    Sampler3D<half4> cloudShapeVolume, Sampler3D<half4> cloudDetailVolume, PlanetaryRayFrame rayFrame,
    ActiveCloudSpanState activeSpan, VolumetricCloudLightingContext lightingContext,
    UnpackedAtmosphericOptics unpackedOptics, float3 viewDirectionUnit, float3 sunDirectionUnit,
    float solarLuminosityScale, float innerRadiusMeters, float cloudThicknessMeters, float cloudCoverage,
    float rayCoverageThreshold, float peakExtinctionPerMeter, float totalSpanMeters, float spanEntryMeters,
    float spanLengthMeters, float spanOffsetBaseMeters, float stretchRate, float inverseExponentialSpan,
    float stepRatio, float ditherFraction, int startStepIndex, int endStepIndex, float priorTransmittance,
    float maximumSurfaceDistanceMeters, bool nearBrightCelestialDisc,
    MidLayerCloudShellGeometry midGeometry = (MidLayerCloudShellGeometry)0, float planetRadiusMeters = 6371000.0,
    float3 scalarTerrainBounceRadianceRgb = float3(0.0, 0.0, 0.0), float windDriftAngleRadians = 0.0
) {
    static const int totalStepCount = 36;
    const float inverseThickness = 1.0 / cloudThicknessMeters;
    const float inverseSpanMeters = 1.0 / max(spanLengthMeters, 1.0e-3);
    const float spanOffsetLimitMeters = spanOffsetBaseMeters + spanLengthMeters;
    const bool hasSurfaceDistanceLimit = maximumSurfaceDistanceMeters >= 0.0;
    const float transmittanceEarlyOutThreshold = nearBrightCelestialDisc ? 1.0e-7 : 0.005;
    VolumetricCloudSpanAccumulator accumulator = initializeVolumetricCloudSpanAccumulator(
        startStepIndex, totalStepCount, stretchRate, totalSpanMeters, inverseExponentialSpan
    );

    for (int stepIndex = startStepIndex; stepIndex < endStepIndex; ++stepIndex) {
        float rawStepMeters = 0.0;
        float clampedStartMeters = 0.0;
        float localStepMeters = 0.0;
        bool reachedLimit = false;
        if (!advanceVolumetricCloudSpanStep(
                stepIndex, totalStepCount, stepRatio, totalSpanMeters, inverseExponentialSpan, spanOffsetBaseMeters,
                spanOffsetLimitMeters, accumulator, rawStepMeters, clampedStartMeters, localStepMeters, reachedLimit)) {
            if (reachedLimit) {
                break;
            }
            continue;
        }
        const VolumetricCloudStepGeometry stepGeometry = evaluateLowCloudStepGeometry(
            rayFrame, activeSpan, viewDirectionUnit, innerRadiusMeters, inverseThickness, inverseSpanMeters,
            spanEntryMeters, spanOffsetBaseMeters, rawStepMeters, clampedStartMeters, localStepMeters, ditherFraction,
            hasSurfaceDistanceLimit, maximumSurfaceDistanceMeters
        );
        if (stepGeometry.hitSurfaceLimit) {
            break;
        }
        if (!stepGeometry.valid) {
            continue;
        }
        const float cumulativeTransmittance = priorTransmittance * accumulator.spanTransmittance;
        VolumetricCloudStepState stepState;
        const float baseProceduralDensity = evaluateVolumetricCloudDensity3D(
            cloudShapeVolume, cloudDetailVolume, stepGeometry.sampleShearedPosition,
            stepGeometry.sampleShearedUpDirection, stepGeometry.sampleMacroField, stepGeometry.heightFraction,
            cloudCoverage, rayCoverageThreshold, stepGeometry.pixelFootprintMeters, rawStepMeters,
            cumulativeTransmittance >= 0.015, stepState
        );
        const float localDensity = composeAdvectedAndAnvilVolumetricCloudDensity(
            baseProceduralDensity, stepGeometry.sampleMacroField, stepGeometry.heightFraction, cloudCoverage, 0.0, 0.0
        );
        if (localDensity <= 0.002) {
            continue;
        }
        const float segmentTransmittance = exp(
            -localDensity * peakExtinctionPerMeter * stepGeometry.effectiveStepMeters * stepGeometry.sampleHorizonFade
        );
        const float segmentWeight = accumulator.spanTransmittance * (1.0 - segmentTransmittance);
        accumulator.weightedDistanceSum += segmentWeight * stepGeometry.actualDistanceFromObserver;
        accumulator.weightSum += segmentWeight;
        if (cumulativeTransmittance >= 0.004) {
            const float externalShadowOpticalDepth = midGeometry.active
                ? evaluateMidLayerShadowOpticalDepthOntoLowCloud(
                      cloudShapeVolume, stepGeometry.samplePosition, sunDirectionUnit, planetRadiusMeters, midGeometry,
                      windDriftAngleRadians, unpackedOptics.multiScatterWeight)
                : 0.0;
            const float localOpticalDepthFromBase =
                localDensity * peakExtinctionPerMeter * (stepGeometry.heightFraction * cloudThicknessMeters * 0.45);
            const float3 terrainBounceScattering = evaluateTerrainBounceUndersideAttenuation(
                scalarTerrainBounceRadianceRgb, stepGeometry.heightFraction, localOpticalDepthFromBase, cloudCoverage
            );
            accumulateLowCloudStepScattering(
                cloudShapeVolume, cloudDetailVolume, activeSpan, lightingContext, unpackedOptics, stepGeometry,
                stepState, sunDirectionUnit, solarLuminosityScale, cloudThicknessMeters, inverseThickness,
                cloudCoverage, rayCoverageThreshold, peakExtinctionPerMeter, rawStepMeters, localDensity,
                cumulativeTransmittance, segmentWeight, externalShadowOpticalDepth, terrainBounceScattering,
                accumulator.spanRadiance
            );
        }
        if (finalizeAndTestCloudStepTransmittance(
                segmentTransmittance, priorTransmittance, transmittanceEarlyOutThreshold, nearBrightCelestialDisc,
                accumulator)) {
            break;
        }
    }

    return finalizeVolumetricCloudSample(
        float3(accumulator.spanRadiance), accumulator.spanTransmittance, accumulator.weightedDistanceSum,
        accumulator.weightSum, max(0.0, spanEntryMeters + 0.5 * spanLengthMeters - rayFrame.observerProjectionMeters)
    );
}
