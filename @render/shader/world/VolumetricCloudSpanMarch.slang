// Single-span geometrically-spaced 3D volumetric cloud raymarcher with surface distance clipping, Hoskins step
// dither, solar/lunar light-marching, pressure-consistent diffuse sky-dome fill, and magma-ocean underglow.
// Hoisting per-span setup outside this loop minimizes live Metal SIMD registers across all 24 march steps.
// References: Wrenninge (2012, 2013); Hoskins (2014); Schneider & Vos (2015) (docs/credits.md).
#pragma once

#include "world/PlanetaryRayGeometry.slang"
#include "world/VolumetricCloudLightMarch.slang"

// Keep exact 1e-7 Beer-Lambert transmittance integration within ~5 deg of the Sun or an active Moon photosphere so
// opaque overcast decks never leak a bright disc ghost, while exiting early at 0.005 across the remaining sky.
bool isViewNearBrightCelestialDisc(
    float3 viewDirectionUnit, float3 sunDirectionUnit, VolumetricCloudLightingContext lightingContext
) {
    return (dot(viewDirectionUnit, sunDirectionUnit) > 0.996) ||
        (lightingContext.hasMoon && dot(viewDirectionUnit, lightingContext.normalizedMoonDirection) > 0.996);
}

VolumetricCloudSample marchVolumetricCloudSingleSpan(
    Sampler3D<half4> cloudShapeVolume, Sampler3D<half4> cloudDetailVolume,
    PlanetaryRayFrame rayFrame, ActiveCloudSpanState activeSpan, VolumetricCloudLightingContext lightingContext,
    UnpackedAtmosphericOptics unpackedOptics, float3 viewDirectionUnit, float3 sunDirectionUnit,
    float solarLuminosityScale, float innerRadiusMeters, float cloudThicknessMeters, float cloudCoverage,
    float rayCoverageThreshold, float peakExtinctionPerMeter, float totalSpanMeters, float spanEntryMeters,
    float spanLengthMeters, float spanOffsetBaseMeters, float stretchRate, float inverseExponentialSpan,
    float stepRatio, float ditherFraction, int startStepIndex, int endStepIndex, float priorTransmittance,
    float maximumSurfaceDistanceMeters, bool nearBrightCelestialDisc
) {
    static const int totalStepCount = 24;
    const float inverseThickness = 1.0 / cloudThicknessMeters;
    const float inverseSpanMeters = 1.0 / max(spanLengthMeters, 1.0e-3);
    const float spanOffsetLimitMeters = spanOffsetBaseMeters + spanLengthMeters;
    const bool hasSurfaceDistanceLimit = maximumSurfaceDistanceMeters >= 0.0;
    const float transmittanceEarlyOutThreshold = nearBrightCelestialDisc ? 1.0e-7 : 0.005;

    float exponentialEdge = startStepIndex > 0 ? exp(stretchRate * (float(startStepIndex) / float(totalStepCount))) : 1.0;
    float offsetStartMeters = startStepIndex > 0
        ? (totalSpanMeters * (exponentialEdge - 1.0) * inverseExponentialSpan)
        : 0.0;
    float spanTransmittance = 1.0;
    half3 spanRadiance = half3(0.0h, 0.0h, 0.0h);
    float weightedDistanceSum = 0.0;
    float weightSum = 0.0;

    for (int stepIndex = startStepIndex; stepIndex < endStepIndex; ++stepIndex) {
        exponentialEdge *= stepRatio;
        const float rawOffsetStartMeters = offsetStartMeters;
        const float rawOffsetEndMeters = (stepIndex == totalStepCount - 1)
            ? totalSpanMeters
            : (totalSpanMeters * (exponentialEdge - 1.0) * inverseExponentialSpan);
        offsetStartMeters = rawOffsetEndMeters;
        const float rawStepMeters = max(0.0, rawOffsetEndMeters - rawOffsetStartMeters);
        const float clampedStartMeters = max(rawOffsetStartMeters, spanOffsetBaseMeters);
        const float clampedEndMeters = min(rawOffsetEndMeters, spanOffsetLimitMeters);
        const float localStepMeters = clampedEndMeters - clampedStartMeters;
        if (localStepMeters <= 1.0e-3) {
            if (rawOffsetStartMeters >= spanOffsetLimitMeters) {
                break;
            }
            continue;
        }
        const float stepStartRayMeters = spanEntryMeters + (clampedStartMeters - spanOffsetBaseMeters);
        const float approximateDistanceMeters =
            max(1.0, (stepStartRayMeters + 0.5 * localStepMeters) - rayFrame.observerProjectionMeters);
        const float ditherAmplitude = lerp(0.24, 1.0, smoothstep(200.0, 500.0, rawStepMeters)) *
            (1.0 - smoothstep(85000.0, 185000.0, approximateDistanceMeters));
        const float localDitherFraction = 0.5 + ditherAmplitude * (ditherFraction - 0.5);

        float effectiveStepMeters = localStepMeters;
        float sampleRayMeters = stepStartRayMeters + localDitherFraction * localStepMeters;
        if (hasSurfaceDistanceLimit) {
            const float2 clippedStep = evaluateConcentricShellSurfaceClippedStep(
                stepStartRayMeters, rayFrame.observerProjectionMeters, localStepMeters, localDitherFraction,
                maximumSurfaceDistanceMeters
            );
            if (clippedStep.x <= 0.0) {
                break;
            }
            effectiveStepMeters = clippedStep.x;
            sampleRayMeters = clippedStep.y;
        }
        const float actualDistanceFromObserver = max(0.0, sampleRayMeters - rayFrame.observerProjectionMeters);
        const float clampedDistanceFromObserver = max(1.0, actualDistanceFromObserver);
        const float sampleHorizonFade = 1.0 - smoothstep(240000.0, 460000.0, clampedDistanceFromObserver);
        if (sampleHorizonFade <= 1.0e-4) {
            continue;
        }
        const float3 samplePosition = rayFrame.closestPointMeters + viewDirectionUnit * sampleRayMeters;
        const float sampleRadiusMeters = length(samplePosition);
        const float3 sampleUpDirection = samplePosition / max(sampleRadiusMeters, 1.0);
        const float heightFraction = saturate((sampleRadiusMeters - innerRadiusMeters) * inverseThickness);
        const float pixelFootprintMeters = clampedDistanceFromObserver * 0.0012;
        const float spanFraction = saturate((sampleRayMeters - spanEntryMeters) * inverseSpanMeters);
        const float2 interpolatedShearRotation =
            normalize(lerp(activeSpan.startShearRotation, activeSpan.endShearRotation, spanFraction));
        const float3 sampleShearedPosition =
            rotateDirectionAroundSpinAxis(samplePosition, interpolatedShearRotation.x, interpolatedShearRotation.y);
        const float3 sampleShearedUpDirection =
            rotateDirectionAroundSpinAxis(sampleUpDirection, interpolatedShearRotation.x, interpolatedShearRotation.y);
        const float sampleMacroField = spanFraction < 0.5
            ? lerp(activeSpan.macroStart, activeSpan.macroMidpoint, spanFraction * 2.0)
            : lerp(activeSpan.macroMidpoint, activeSpan.macroEnd, (spanFraction - 0.5) * 2.0);

        const float cumulativeTransmittance = priorTransmittance * spanTransmittance;
        VolumetricCloudStepState stepState;
        const float localDensity = evaluateVolumetricCloudDensity3D(
            cloudShapeVolume, cloudDetailVolume, sampleShearedPosition, sampleShearedUpDirection, sampleMacroField,
            heightFraction, cloudCoverage, rayCoverageThreshold, pixelFootprintMeters, rawStepMeters,
            cumulativeTransmittance >= 0.015, stepState
        );
        if (localDensity <= 0.002) {
            continue;
        }

        const float segmentTransmittance =
            exp(-localDensity * peakExtinctionPerMeter * effectiveStepMeters * sampleHorizonFade);
        const float segmentWeight = spanTransmittance * (1.0 - segmentTransmittance);
        weightedDistanceSum += segmentWeight * actualDistanceFromObserver;
        weightSum += segmentWeight;
        if (cumulativeTransmittance >= 0.004) {
            const float3 stepDirectSunlight = lerp(activeSpan.startSunlight, activeSpan.endSunlight, spanFraction);
            const float stepSunEnergy = max(stepDirectSunlight.x, max(stepDirectSunlight.y, stepDirectSunlight.z));
            const half undersideShadowRelief = lerp(
                half(1.0h),
                lerp(half(0.45h), half(1.0h), smoothstep(half(0.0h), half(0.35h), half(heightFraction))),
                lightingContext.lowSunUndersideFactor);

            half3 directCloudScattering = half3(0.0h, 0.0h, 0.0h);
            if (stepSunEnergy > 1.0e-5) {
                directCloudScattering += evaluateVolumetricCloudSolarScattering(
                    cloudShapeVolume, cloudDetailVolume, sampleShearedPosition, sampleShearedUpDirection,
                    sampleUpDirection, sunDirectionUnit, interpolatedShearRotation.x, interpolatedShearRotation.y,
                    sampleMacroField, heightFraction, localDensity, cloudThicknessMeters, inverseThickness,
                    cloudCoverage, rayCoverageThreshold, peakExtinctionPerMeter, pixelFootprintMeters, rawStepMeters,
                    stepState, cumulativeTransmittance, undersideShadowRelief, lightingContext.powderStrength,
                    lightingContext.sunWrenningePhases, stepDirectSunlight
                );
            }
            if (lightingContext.enableMoonlitClouds && stepSunEnergy < 0.08) {
                directCloudScattering += evaluateVolumetricCloudLunarScattering(
                    cloudShapeVolume, sampleShearedPosition, sampleShearedUpDirection, sampleUpDirection,
                    lightingContext.normalizedMoonDirection, interpolatedShearRotation.x, interpolatedShearRotation.y,
                    sampleMacroField, heightFraction, localDensity, cloudThicknessMeters, inverseThickness,
                    cloudCoverage, rayCoverageThreshold, peakExtinctionPerMeter, pixelFootprintMeters, rawStepMeters,
                    stepState, lightingContext.moonWrenningePhases, lightingContext.effectiveLunarGain,
                    stepSunEnergy, lightingContext.effectiveLunarCloudTint
                );
            }
            const half3 diffuseAndThermalScattering = clampLinearRadianceToSafeHalf3(
                evaluateVolumetricCloudDiffuseAndThermalScattering(
                    unpackedOptics.multiScatterTint, lightingContext.cloudTopDownPenetration,
                    lightingContext.cloudTwilightWarmth, unpackedOptics.multiScatterWeight,
                    lightingContext.diffuseSolarVisibility, solarLuminosityScale, heightFraction,
                    lightingContext.hasThermalUnderglow, unpackedOptics.lowerThermalRadiance
                ));
            const half3 localScattering = min(
                directCloudScattering + diffuseAndThermalScattering,
                half3(half(maximumSafeHalfFloatRadiance), half(maximumSafeHalfFloatRadiance),
                      half(maximumSafeHalfFloatRadiance)));
            spanRadiance = min(
                spanRadiance + half(segmentWeight) * (lightingContext.cloudAlbedo * localScattering),
                half3(half(maximumSafeHalfFloatRadiance), half(maximumSafeHalfFloatRadiance),
                      half(maximumSafeHalfFloatRadiance)));
        }
        spanTransmittance *= segmentTransmittance;
        if (priorTransmittance * spanTransmittance < transmittanceEarlyOutThreshold) {
            if (!nearBrightCelestialDisc && ((weightSum > 1.0e-4) || (spanTransmittance < 0.9999))) {
                spanTransmittance = 0.0;
            }
            break;
        }
    }

    const float fallbackDistanceMeters =
        max(0.0, spanEntryMeters + 0.5 * spanLengthMeters - rayFrame.observerProjectionMeters);
    return finalizeVolumetricCloudSample(
        float3(spanRadiance), spanTransmittance, weightedDistanceSum, weightSum, fallbackDistanceMeters
    );
}
