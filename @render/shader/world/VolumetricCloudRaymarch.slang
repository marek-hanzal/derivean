// 24-step geometrically-spaced 3D spherical volumetric cloud deck orchestrator with dual-span U-split C0 continuity
// and depth-bounded terrain occlusion (returns separate nearCrossing and farCrossing samples for half-chord compositing).
// References: Wrenninge (2012, 2013); Hoskins (2014); Schneider & Vos (2015) (docs/credits.md).
#pragma once

#include "world/VolumetricCloudSpanMarch.slang"

VolumetricCloudDualCrossingSample evaluateVolumetricCloudDeck3D(
    Sampler3D<half4> cloudShapeVolume, Sampler3D<half4> cloudDetailVolume,
    float3 viewDirectionUnit, float3 sunDirectionUnit, float solarLuminosityScale,
    float3 moonDirectionUnit, float lunarIrradianceScale,
    float3 observerPositionMeters, float planetRadiusMeters, float densityScaleHeightMeters,
    float solarAngularRadiusRadians, AtmosphericOpticalUniforms optics, float2 clipPositionPixels,
    EclipseGeometry eclipseGeometry = (EclipseGeometry)0, bool enableLunarEclipse = false,
    float maximumSurfaceDistanceMeters = -1.0, float lunarEclipseUmbraWeight = 0.0
) {
    VolumetricCloudDualCrossingSample result;
    result.nearCrossing = makeEmptyVolumetricCloudSample();
    result.farCrossing = result.nearCrossing;

    const float cloudBaseAltitudeMeters = optics.cloudDeckAltitudeCoverageAndExtinction.x;
    const float cloudThicknessMeters = optics.cloudDeckAltitudeCoverageAndExtinction.y;
    const float cloudCoverage = saturate(optics.cloudDeckAltitudeCoverageAndExtinction.z);
    const float peakExtinctionPerMeter =
        max(optics.cloudDeckAltitudeCoverageAndExtinction.w, 0.0) * smoothstep(0.0, 0.05, cloudCoverage);
    if (cloudCoverage <= 1.0e-4 || cloudThicknessMeters <= 1.0 || peakExtinctionPerMeter <= 1.0e-8) {
        return result;
    }

    const PlanetaryRayFrame rayFrame = buildPlanetaryRayFrame(observerPositionMeters, viewDirectionUnit);
    const float innerRadiusMeters = planetRadiusMeters + cloudBaseAltitudeMeters;
    const float outerRadiusMeters = innerRadiusMeters + cloudThicknessMeters;
    const bool hasSurfaceDistanceLimit = maximumSurfaceDistanceMeters >= 0.0;
    const ConcentricShellRaySpans spans = intersectBoundedConcentricSphereShell(
        rayFrame, planetRadiusMeters, innerRadiusMeters, outerRadiusMeters, 460000.0
    );
    const float entryDistanceFromObserver = max(0.0, spans.firstEntryMeters - rayFrame.observerProjectionMeters);
    if (!spans.valid || entryDistanceFromObserver >= 460000.0 ||
        (hasSurfaceDistanceLimit && entryDistanceFromObserver >= maximumSurfaceDistanceMeters)) {
        return result;
    }

    static const int stepCount = 24;
    const float stretchRate = clamp(spans.totalSpanMeters / 28000.0, 0.01, 2.4);
    const float exponentialSpan = exp(stretchRate) - 1.0;
    const float inverseExponentialSpan = 1.0 / exponentialSpan;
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

    const ActiveCloudSpanState firstSpanState = buildActiveCloudSpanState(
        rayFrame.closestPointMeters, viewDirectionUnit, spans.firstEntryMeters, spans.firstExitMeters,
        planetRadiusMeters, rayCoverageThreshold, solarGain, sunDirectionUnit, solarAngularRadiusRadians,
        atmosphereRadiusMeters, safeScaleHeightMeters, inverseScaleHeight, inverseMieScaleHeight, unpackedOptics
    );
    const bool secondSpanReachable = spans.hasSecondSpan &&
        (!hasSurfaceDistanceLimit ||
         max(0.0, spans.secondEntryMeters - rayFrame.observerProjectionMeters) < maximumSurfaceDistanceMeters);
    if (!secondSpanReachable && !firstSpanState.hasPossibleClouds) {
        return result;
    }

    const VolumetricCloudLightingContext lightingContext = prepareVolumetricCloudLightingContext(
        midpointPosition, midpointRadiusMeters, planetRadiusMeters, inverseScaleHeight, inverseMieScaleHeight,
        viewDirectionUnit, sunDirectionUnit, moonDirectionUnit, lunarIrradianceScale, lunarSolarVisibility, optics,
        unpackedOptics, lunarEclipseUmbraWeight
    );

    int splitStepIndex = stepCount;
    if (spans.hasSecondSpan) {
        const float firstSpanFraction = saturate(spans.firstSpanMeters / max(spans.totalSpanMeters, 1.0e-3));
        const float splitStepContinuous =
            (log(1.0 + firstSpanFraction * exponentialSpan) / stretchRate) * float(stepCount);
        splitStepIndex = clamp(int(floor(splitStepContinuous)), 0, stepCount - 1);
    }

    const bool nearBrightCelestialDisc =
        isViewNearBrightCelestialDisc(viewDirectionUnit, sunDirectionUnit, lightingContext);
    const float transmittanceEarlyOutThreshold = nearBrightCelestialDisc ? 1.0e-7 : 0.005;

    if (firstSpanState.hasPossibleClouds) {
        result.nearCrossing = marchVolumetricCloudSingleSpan(
            cloudShapeVolume, cloudDetailVolume, rayFrame, firstSpanState, lightingContext, unpackedOptics,
            viewDirectionUnit, sunDirectionUnit, solarLuminosityScale, innerRadiusMeters, cloudThicknessMeters,
            cloudCoverage, rayCoverageThreshold, peakExtinctionPerMeter, spans.totalSpanMeters, spans.firstEntryMeters,
            spans.firstSpanMeters, 0.0, stretchRate, inverseExponentialSpan, stepRatio, ditherFraction, 0,
            spans.hasSecondSpan ? (splitStepIndex + 1) : stepCount, 1.0, maximumSurfaceDistanceMeters,
            nearBrightCelestialDisc
        );
    }
    const float untaperedNearTransmittance = result.nearCrossing.transmittance;
    if (secondSpanReachable && untaperedNearTransmittance >= transmittanceEarlyOutThreshold) {
        const ActiveCloudSpanState secondSpanState = buildActiveCloudSpanState(
            rayFrame.closestPointMeters, viewDirectionUnit, spans.secondEntryMeters, spans.secondExitMeters,
            planetRadiusMeters, rayCoverageThreshold, solarGain, sunDirectionUnit, solarAngularRadiusRadians,
            atmosphereRadiusMeters, safeScaleHeightMeters, inverseScaleHeight, inverseMieScaleHeight, unpackedOptics
        );
        if (secondSpanState.hasPossibleClouds) {
            result.farCrossing = marchVolumetricCloudSingleSpan(
                cloudShapeVolume, cloudDetailVolume, rayFrame, secondSpanState, lightingContext, unpackedOptics,
                viewDirectionUnit, sunDirectionUnit, solarLuminosityScale, innerRadiusMeters, cloudThicknessMeters,
                cloudCoverage, rayCoverageThreshold, peakExtinctionPerMeter, spans.totalSpanMeters,
                spans.secondEntryMeters, spans.secondSpanMeters, spans.firstSpanMeters, stretchRate,
                inverseExponentialSpan, stepRatio, ditherFraction, splitStepIndex, stepCount,
                untaperedNearTransmittance, maximumSurfaceDistanceMeters, nearBrightCelestialDisc
            );
        }
    }
    // Apply the off-disc early-out taper at most once on the final active crossing so dual-span rays never double-taper,
    // never fabricate a phantom opaque farCrossing, and match single-span transmittance C0-continuously at the tangent.
    if (!nearBrightCelestialDisc) {
        if (result.farCrossing.hitCloudDeck) {
            if (result.farCrossing.transmittance > 0.0) {
                const float untaperedTotalTransmittance =
                    untaperedNearTransmittance * result.farCrossing.transmittance;
                result.farCrossing.transmittance *= smoothstep(0.005, 0.012, untaperedTotalTransmittance);
            }
        } else if (result.nearCrossing.hitCloudDeck && result.nearCrossing.transmittance > 0.0) {
            result.nearCrossing.transmittance *= smoothstep(0.005, 0.012, untaperedNearTransmittance);
        }
    }
    return result;
}
