// 24-step geometrically-spaced 3D spherical volumetric cloud deck raymarcher with dual-span U-split C0 continuity,
// step-adaptive Hoskins isotropic dither, solar/lunar light-marching, sky-dome fill, and magma-ocean underglow.
// References: Wrenninge (2012, 2013); Hoskins (2014); Schneider & Vos (2015) (docs/credits.md).
#pragma once

#include "world/PlanetaryRayGeometry.slang"
#include "world/VolumetricCloudLightMarch.slang"

VolumetricCloudSample evaluateVolumetricCloudDeck3D(
    Sampler3D cloudShapeVolume, Sampler3D cloudDetailVolume,
    float3 viewDirectionUnit, float3 sunDirectionUnit, float solarLuminosityScale,
    float3 moonDirectionUnit, float lunarIrradianceScale,
    float3 observerPositionMeters, float planetRadiusMeters, float densityScaleHeightMeters,
    float solarAngularRadiusRadians, AtmosphericOpticalUniforms optics, float2 clipPositionPixels,
    EclipseGeometry eclipseGeometry = (EclipseGeometry)0, bool enableLunarEclipse = false
) {
    VolumetricCloudSample result;
    result.radiance = float3(0.0, 0.0, 0.0);
    result.transmittance = 1.0;
    result.meanHitDistanceMeters = -1.0;
    result.hitCloudDeck = false;

    const float cloudBaseAltitudeMeters = optics.cloudDeckAltitudeCoverageAndExtinction.x;
    const float cloudThicknessMeters = optics.cloudDeckAltitudeCoverageAndExtinction.y;
    const float cloudCoverage = saturate(optics.cloudDeckAltitudeCoverageAndExtinction.z);
    const float cloudCoverageFade = smoothstep(0.0, 0.05, cloudCoverage);
    const float peakExtinctionPerMeter = max(optics.cloudDeckAltitudeCoverageAndExtinction.w, 0.0) * cloudCoverageFade;
    if (cloudCoverage <= 1.0e-4 || cloudThicknessMeters <= 1.0 || peakExtinctionPerMeter <= 1.0e-8) {
        return result;
    }

    const PlanetaryRayFrame rayFrame = buildPlanetaryRayFrame(observerPositionMeters, viewDirectionUnit);
    const float innerRadiusMeters = planetRadiusMeters + cloudBaseAltitudeMeters;
    const float outerRadiusMeters = innerRadiusMeters + cloudThicknessMeters;
    // Extend cloud reach past the limb-to-cloud-base tangent distance (~224-385 km at 0.5-3 km altitude) and match
    // sampleHorizonFade's exact 460 km zero cutoff so invisible far fragments never spawn spurious second spans.
    const float maximumCloudDistanceMeters = 460000.0;
    const ConcentricShellRaySpans spans = intersectBoundedConcentricSphereShell(
        rayFrame, planetRadiusMeters, innerRadiusMeters, outerRadiusMeters, maximumCloudDistanceMeters
    );
    if (!spans.valid) {
        return result;
    }
    const float entryDistanceFromObserver = max(0.0, spans.firstEntryMeters - rayFrame.observerProjectionMeters);
    if (entryDistanceFromObserver >= maximumCloudDistanceMeters) {
        return result;
    }

    // Geometrically-spaced 24-step march packs fine steps into the 2-35 km cumulus dome zone while preserving fine
    // enough vertical sampling across 20-70 km horizon decks (C-infinity across all four concentric shell boundaries).
    static const int stepCount = 24;
    const float stretchRate = clamp(spans.totalSpanMeters / 28000.0, 0.01, 2.4);
    const float inverseExponentialSpan = 1.0 / (exp(stretchRate) - 1.0);
    const float stepRatio = exp(stretchRate / float(stepCount));
    const float ditherFraction = evaluateIsotropicCloudDither(clipPositionPixels);

    const float safeScaleHeightMeters = max(densityScaleHeightMeters, 1.0);
    const float inverseScaleHeight = 1.0 / safeScaleHeightMeters;
    const float atmosphereRadiusMeters = planetRadiusMeters + atmosphereTopInScaleHeights * safeScaleHeightMeters;
    const UnpackedAtmosphericOptics unpackedOptics = unpackAtmosphericOptics(optics);
    const float inverseMieScaleHeight = inverseScaleHeight / unpackedOptics.mieScaleHeightRatio;
    const float rayCoverageThreshold = evaluateCloudCoverageThreshold(cloudCoverage);

    float3 midpointPosition = float3(0.0, 0.0, 0.0);
    float midpointRadiusMeters = 0.0;
    float midpointDistanceFromObserver = 0.0;
    evaluateConcentricShellSpanMidpoint(
        rayFrame, spans, viewDirectionUnit, midpointPosition, midpointRadiusMeters, midpointDistanceFromObserver
    );

    const float lunarSolarVisibility = solarLuminosityScale > 0.0
        ? evaluateLunarSolarVisibilityAtMeters(midpointPosition, planetRadiusMeters, eclipseGeometry, enableLunarEclipse)
        : 1.0;
    const float solarGain = solarLuminosityScale * lunarSolarVisibility;

    // Hold ONLY one active span payload across the 24-step loop to preserve full Metal SIMD occupancy.
    ActiveCloudSpanState activeSpan = buildActiveCloudSpanState(
        rayFrame.closestPointMeters, viewDirectionUnit, spans.firstEntryMeters, spans.firstExitMeters,
        planetRadiusMeters, rayCoverageThreshold, solarGain, sunDirectionUnit, solarAngularRadiusRadians,
        atmosphereRadiusMeters, safeScaleHeightMeters, inverseScaleHeight, inverseMieScaleHeight, unpackedOptics
    );
    if (!spans.hasSecondSpan && !activeSpan.hasPossibleClouds) {
        return result;
    }

    const VolumetricCloudLightingContext lightingContext = prepareVolumetricCloudLightingContext(
        midpointPosition, midpointRadiusMeters, planetRadiusMeters, inverseScaleHeight, inverseMieScaleHeight,
        viewDirectionUnit, sunDirectionUnit, moonDirectionUnit, lunarIrradianceScale, lunarSolarVisibility, optics,
        unpackedOptics
    );
    const float3 directLunarCloudTint = float3(0.84, 0.90, 1.00);
    const float inverseThickness = 1.0 / cloudThicknessMeters;
    const float inverseFirstSpanMeters = 1.0 / max(spans.firstSpanMeters, 1.0e-3);
    const float inverseSecondSpanMeters = 1.0 / max(spans.secondSpanMeters, 1.0e-3);

    float transmittance = 1.0;
    float3 accumulatedRadiance = float3(0.0, 0.0, 0.0);
    float weightedDistanceSum = 0.0;
    float weightSum = 0.0;
    float exponentialEdge = 1.0;
    float offsetStartMeters = 0.0;
    bool loadedSecondSpan = false;
    for (int stepIndex = 0; stepIndex < stepCount; ++stepIndex) {
        exponentialEdge *= stepRatio;
        const float offsetEndMeters = (stepIndex == stepCount - 1)
            ? spans.totalSpanMeters
            : (spans.totalSpanMeters * (exponentialEdge - 1.0) * inverseExponentialSpan);
        const float localStepMeters = max(0.0, offsetEndMeters - offsetStartMeters);
        const float midpointOffsetStepMeters = offsetStartMeters + 0.5 * localStepMeters;
        const float midpointStepRayMeters = midpointOffsetStepMeters <= spans.firstSpanMeters
            ? (spans.firstEntryMeters + midpointOffsetStepMeters)
            : (spans.secondEntryMeters + (midpointOffsetStepMeters - spans.firstSpanMeters));
        const float approximateDistanceMeters = max(1.0, midpointStepRayMeters - rayFrame.observerProjectionMeters);
        const float nearStepDither = lerp(0.24, 1.0, smoothstep(200.0, 500.0, localStepMeters));
        const float ditherAmplitude = nearStepDither * (1.0 - smoothstep(85000.0, 185000.0, approximateDistanceMeters));
        const float localDitherFraction = 0.5 + ditherAmplitude * (ditherFraction - 0.5);
        const float marchOffsetMeters = offsetStartMeters + localDitherFraction * localStepMeters;
        offsetStartMeters = offsetEndMeters;
        if (localStepMeters <= 1.0e-3) {
            continue;
        }
        const bool inSecondSpan = spans.hasSecondSpan && (marchOffsetMeters > spans.firstSpanMeters);
        if (inSecondSpan && !loadedSecondSpan) {
            loadedSecondSpan = true;
            activeSpan = buildActiveCloudSpanState(
                rayFrame.closestPointMeters, viewDirectionUnit, spans.secondEntryMeters, spans.secondExitMeters,
                planetRadiusMeters, rayCoverageThreshold, solarGain, sunDirectionUnit, solarAngularRadiusRadians,
                atmosphereRadiusMeters, safeScaleHeightMeters, inverseScaleHeight, inverseMieScaleHeight, unpackedOptics
            );
            if (!activeSpan.hasPossibleClouds) {
                break;
            }
        }
        if (!activeSpan.hasPossibleClouds) {
            continue;
        }
        const float sampleRayMeters = inSecondSpan
            ? (spans.secondEntryMeters + (marchOffsetMeters - spans.firstSpanMeters))
            : (spans.firstEntryMeters + marchOffsetMeters);
        const float distanceFromObserver = max(1.0, sampleRayMeters - rayFrame.observerProjectionMeters);
        const float sampleHorizonFade = 1.0 - smoothstep(240000.0, 460000.0, distanceFromObserver);
        if (sampleHorizonFade <= 1.0e-4) {
            continue;
        }
        const float3 samplePosition = rayFrame.closestPointMeters + viewDirectionUnit * sampleRayMeters;
        const float sampleRadiusMeters = length(samplePosition);
        const float3 sampleUpDirection = samplePosition / max(sampleRadiusMeters, 1.0);
        const float heightFraction = saturate((sampleRadiusMeters - innerRadiusMeters) * inverseThickness);
        const float pixelFootprintMeters = distanceFromObserver * 0.0012;
        const float spanFraction = inSecondSpan
            ? saturate((marchOffsetMeters - spans.firstSpanMeters) * inverseSecondSpanMeters)
            : saturate(marchOffsetMeters * inverseFirstSpanMeters);
        const float2 interpolatedShearRotation =
            normalize(lerp(activeSpan.startShearRotation, activeSpan.endShearRotation, spanFraction));
        const float cosineShear = interpolatedShearRotation.x;
        const float sineShear = interpolatedShearRotation.y;
        const float3 sampleShearedPosition = rotateDirectionAroundSpinAxis(samplePosition, cosineShear, sineShear);
        const float3 sampleShearedUpDirection = rotateDirectionAroundSpinAxis(sampleUpDirection, cosineShear, sineShear);
        const float sampleMacroField = spanFraction < 0.5
            ? lerp(activeSpan.macroStart, activeSpan.macroMidpoint, spanFraction * 2.0)
            : lerp(activeSpan.macroMidpoint, activeSpan.macroEnd, (spanFraction - 0.5) * 2.0);

        float shapeMipLevel = 0.0;
        float detailMipLevel = 0.0;
        float detailWeight = 0.0;
        float detailBillow = 0.5;
        const float localDensity = evaluateVolumetricCloudDensity3D(
            cloudShapeVolume, cloudDetailVolume, sampleShearedPosition, sampleShearedUpDirection, sampleMacroField,
            heightFraction, cloudCoverage, rayCoverageThreshold, pixelFootprintMeters, localStepMeters,
            transmittance >= 0.015, shapeMipLevel, detailMipLevel, detailWeight, detailBillow
        );
        if (localDensity <= 0.002) {
            continue;
        }

        const float segmentOpticalDepth = localDensity * peakExtinctionPerMeter * localStepMeters * sampleHorizonFade;
        const float segmentTransmittance = exp(-segmentOpticalDepth);
        if (transmittance >= 0.004) {
            const float segmentWeight = transmittance * (1.0 - segmentTransmittance);
            const float3 stepDirectSunlight = lerp(activeSpan.startSunlight, activeSpan.endSunlight, spanFraction);
            const float stepSunEnergy = max(stepDirectSunlight.x, max(stepDirectSunlight.y, stepDirectSunlight.z));
            const float undersideShadowRelief =
                lerp(1.0, lerp(0.45, 1.0, smoothstep(0.0, 0.35, heightFraction)), lightingContext.lowSunUndersideFactor);

            float3 directCloudScattering = float3(0.0, 0.0, 0.0);
            if (stepSunEnergy > 1.0e-5) {
                directCloudScattering += evaluateVolumetricCloudSolarScattering(
                    cloudShapeVolume, cloudDetailVolume, sampleShearedPosition, sampleShearedUpDirection,
                    sampleUpDirection, sunDirectionUnit, cosineShear, sineShear, sampleMacroField, heightFraction,
                    localDensity, cloudThicknessMeters, inverseThickness, cloudCoverage, rayCoverageThreshold,
                    peakExtinctionPerMeter, pixelFootprintMeters, localStepMeters, shapeMipLevel, detailMipLevel,
                    detailWeight, detailBillow, transmittance, undersideShadowRelief, lightingContext.powderStrength,
                    lightingContext.sunWrenningePhases, stepDirectSunlight
                );
            }
            if (lightingContext.enableMoonlitClouds && stepSunEnergy < 0.08) {
                directCloudScattering += evaluateVolumetricCloudLunarScattering(
                    cloudShapeVolume, sampleShearedPosition, sampleShearedUpDirection, sampleUpDirection,
                    lightingContext.normalizedMoonDirection, cosineShear, sineShear, sampleMacroField, heightFraction,
                    localDensity, cloudThicknessMeters, inverseThickness, cloudCoverage, rayCoverageThreshold,
                    peakExtinctionPerMeter, pixelFootprintMeters, localStepMeters, shapeMipLevel,
                    lightingContext.moonWrenningePhases, lightingContext.effectiveLunarGain, stepSunEnergy,
                    directLunarCloudTint
                );
            }

            const float heightAmbientFactor = 0.045 + 0.14 * pow(heightFraction, 0.92);
            float3 localScattering = directCloudScattering +
                (unpackedOptics.multiScatterTint * lightingContext.cloudTopDownPenetration *
                 lightingContext.cloudTwilightWarmth) *
                    (heightAmbientFactor * lightingContext.diffuseSolarVisibility * referenceSolarIrradianceOverPi *
                     solarLuminosityScale);
            if (lightingContext.hasThermalUnderglow) {
                localScattering += unpackedOptics.lowerThermalRadiance *
                    (0.42 * (1.0 - 0.65 * heightFraction) * exp(-1.2 * heightFraction));
            }
            accumulatedRadiance += segmentWeight * (lightingContext.cloudAlbedo * localScattering);
            weightedDistanceSum += segmentWeight * distanceFromObserver;
            weightSum += segmentWeight;
        }
        transmittance *= segmentTransmittance;
        if (transmittance < 1.0e-7) {
            break;
        }
    }

    result.radiance = accumulatedRadiance;
    result.transmittance = transmittance;
    result.hitCloudDeck = (weightSum > 1.0e-4);
    result.meanHitDistanceMeters = result.hitCloudDeck ? (weightedDistanceSum / weightSum) : midpointDistanceFromObserver;
    return result;
}
