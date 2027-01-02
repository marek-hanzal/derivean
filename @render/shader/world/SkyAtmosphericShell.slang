// Spherical atmospheric shell orchestrator and umbrella header: re-exports shared scattering, ray geometry,
// solar transmittance, surface atmospheric lighting, cloud compositing, and hyperbolic-sine segment quadrature.
// References: Bruneton & Neyret (2008); Hillaire (2020); Lee (2015); Lynch & Livingston (2001);
// Chandrasekhar (1960); Eddington (1916); Meador & Weaver (1980); van de Hulst (1980) (docs/credits.md).
#pragma once

#include "world/AtmosphericCloudCompositing.slang"
#include "world/AtmosphericScatteringCommon.slang"
#include "world/AtmosphericShellRaymarch.slang"
#include "world/AtmosphericTransmittance.slang"
#include "world/PlanetaryRayGeometry.slang"
#include "world/SurfaceAtmosphericLighting.slang"

float3 evaluateAtmosphericShellRadiance(
    float3 viewDirectionUnit, float3 sunDirectionUnit, float solarLuminosityScale,
    float3 observerPositionMeters, float planetRadiusMeters, float densityScaleHeightMeters,
    float surfacePressureScale, float solarAngularRadiusRadians, AtmosphericOpticalUniforms optics,
    out float3 viewTransmittance, float visibleSurfaceDistanceMeters = -1.0,
    EclipseGeometry eclipseGeometry = (EclipseGeometry)0, bool enableLunarEclipse = false,
    bool enableLocalGroundFog = true,
    AtmosphericDualCrossingCloudInputs inputCloudLayers = makeEmptyDualCrossingCloudInputs(),
    float explicitOccluderRadiusMeters = -1.0
) {
    viewTransmittance = float3(1.0, 1.0, 1.0);
    if (surfacePressureScale <= 0.0) {
        return float3(0.0, 0.0, 0.0);
    }
    const float safeScaleHeightMeters = max(densityScaleHeightMeters, 1.0);
    const float atmosphereRadiusMeters = planetRadiusMeters + atmosphereTopInScaleHeights * safeScaleHeightMeters;
    const PlanetaryRayFrame rayFrame = buildPlanetaryRayFrame(observerPositionMeters, viewDirectionUnit);
    const float observerAltitudeMeters = max(0.0, rayFrame.observerRadiusMeters - planetRadiusMeters);
    const float atmosphereDiscriminant =
        atmosphereRadiusMeters * atmosphereRadiusMeters - rayFrame.impactDistanceSquared;

    if (atmosphereDiscriminant <= 0.0) {
        return compositeDualCrossingCloudInputsOnly(inputCloudLayers, viewTransmittance);
    }

    const float atmosphereHalfChordMeters = sqrt(atmosphereDiscriminant);
    const float startMeters = max(rayFrame.observerProjectionMeters, -atmosphereHalfChordMeters);
    float endMeters = atmosphereHalfChordMeters;
    if (visibleSurfaceDistanceMeters >= 0.0) {
        endMeters = min(endMeters, rayFrame.observerProjectionMeters + visibleSurfaceDistanceMeters);
    } else {
        const float requestedOccluderRadiusMeters =
            explicitOccluderRadiusMeters > 0.0 ? explicitOccluderRadiusMeters : planetRadiusMeters;
        const float effectiveOccluderRadiusMeters =
            evaluateEffectiveSolidOccluderRadius(requestedOccluderRadiusMeters, rayFrame.observerRadiusMeters);
        const float surfaceDiscriminant =
            effectiveOccluderRadiusMeters * effectiveOccluderRadiusMeters - rayFrame.impactDistanceSquared;
        if (rayFrame.observerProjectionMeters < 0.0 && surfaceDiscriminant > 0.0) {
            endMeters = -sqrt(surfaceDiscriminant);
        }
    }
    if (endMeters <= startMeters) {
        return compositeDualCrossingCloudInputsOnly(inputCloudLayers, viewTransmittance);
    }

    // Smoothly ramp per-half-chord quadrature density (8..16 over 2..9 km) and hyperbolic-sine spacing scale (2 H ->
    // 14 H over 1..20 km) with observer altitude (uniform across all pixels in a frame).
    const float highAltitudeBlend = smoothstep(1000.0, 20000.0, observerAltitudeMeters);
    const float spacingScaleMeters = lerp(
        max(2.0 * safeScaleHeightMeters, 15000.0),
        max(14.0 * safeScaleHeightMeters, 100000.0),
        highAltitudeBlend
    );
    const int baseSampleCount = 8 + int(clamp(floor((observerAltitudeMeters - 1000.0) / 1000.0), 0.0, 8.0));
    // During an active solar eclipse or twilight (observer solar elevation in [-10.4, +5.7] deg, uniform across all
    // pixels in a frame), refine sky-ray quadrature to resolve the spherical planetary/lunar umbra exit boundary and
    // stratospheric Belt of Venus layer cleanly with zero banding and 0.00 ms daytime overhead.
    const float observerSolarZenithCosine =
        dot(observerPositionMeters, sunDirectionUnit) / max(rayFrame.observerRadiusMeters, 1.0);
    const bool isTwilightSkyRay = (visibleSurfaceDistanceMeters < 0.0) && (solarLuminosityScale > 0.0) &&
        (observerSolarZenithCosine >= -0.18) && (observerSolarZenithCosine <= 0.10);
    int sampleCount = baseSampleCount;
    if (visibleSurfaceDistanceMeters < 0.0) {
        if (isTwilightSkyRay) {
            sampleCount = max(sampleCount, 24);
        }
        if (enableLunarEclipse) {
            sampleCount = max(sampleCount, 20);
        }
    }
    if (visibleSurfaceDistanceMeters >= 0.0) {
        const float segmentLengthMeters = max(0.0, endMeters - startMeters);
        const float lowestRayMeters = clamp(0.0, startMeters, endMeters);
        const float minimumRayAltitudeMeters =
            max(0.0, sqrt(rayFrame.impactDistanceSquared + lowestRayMeters * lowestRayMeters) - planetRadiusMeters);
        const UnpackedAtmosphericOptics unpackedOptics = unpackAtmosphericOptics(optics);
        const float fogExtinctionPerMeter = enableLocalGroundFog ? unpackedOptics.groundFogExtinctionPerMeter : 0.0;
        const float mieScaleHeightMeters = safeScaleHeightMeters * unpackedOptics.mieScaleHeightRatio;
        const float3 peakExtinctionPerMeter =
            unpackedOptics.physicalRayleigh *
                (exp(-minimumRayAltitudeMeters / safeScaleHeightMeters) / safeScaleHeightMeters) +
            unpackedOptics.physicalMieAndAbsorption *
                (exp(-minimumRayAltitudeMeters / mieScaleHeightMeters) / mieScaleHeightMeters) +
            float3(fogExtinctionPerMeter *
                   exp(-minimumRayAltitudeMeters / unpackedOptics.groundFogScaleHeightMeters));
        const float estimatedMaximumOpticalDepth =
            max(peakExtinctionPerMeter.x, max(peakExtinctionPerMeter.y, peakExtinctionPerMeter.z)) *
            segmentLengthMeters;
        const int distanceSamples = int(ceil(segmentLengthMeters / 12000.0));
        const int opticalDepthSamples = int(ceil(estimatedMaximumOpticalDepth * 0.75));
        const int eclipseFloorSamples = (enableLunarEclipse && segmentLengthMeters > 4000.0) ? 8 : 0;
        const int minimumSurfaceSamples =
            (segmentLengthMeters < 150.0 && estimatedMaximumOpticalDepth < 0.05) ? 2 : 4;
        const int maximumSurfaceSamples = max(baseSampleCount, estimatedMaximumOpticalDepth > 8.0 ? 16 : 8);
        sampleCount = clamp(
            max(max(minimumSurfaceSamples, eclipseFloorSamples), max(distanceSamples, opticalDepthSamples)),
            minimumSurfaceSamples, maximumSurfaceSamples
        );
    }

    // Split rays straddling closest approach (s = 0.0) at flight altitudes >= 750 m (or whenever dual cloud crossings
    // are active) into descending [start, 0] and ascending [0, end] half-chords inside a single loop.
    const bool hasDualCloudCrossings =
        (inputCloudLayers.nearCumulus.active && inputCloudLayers.farCumulus.active) ||
        (inputCloudLayers.nearCirrus.active && inputCloudLayers.farCirrus.active);
    const bool splitAtClosestApproach =
        ((observerAltitudeMeters >= 750.0) || hasDualCloudCrossings) && (startMeters < 0.0) && (endMeters > 0.0);
    const int halfCount = splitAtClosestApproach ? 2 : 1;
    float3 totalRadiance = float3(0.0, 0.0, 0.0);
    float3 totalTransmittance = float3(1.0, 1.0, 1.0);
    for (int halfIndex = 0; halfIndex < halfCount; ++halfIndex) {
        const float halfSegmentStartMeters = (splitAtClosestApproach && halfIndex == 1) ? 0.0 : startMeters;
        const float halfSegmentEndMeters = (splitAtClosestApproach && halfIndex == 0) ? 0.0 : endMeters;
        const AtmosphericOrderedCloudLayer halfCumulusLayer = selectHalfChordCloudCrossing(
            inputCloudLayers.nearCumulus, inputCloudLayers.farCumulus, rayFrame.observerProjectionMeters,
            startMeters, endMeters, splitAtClosestApproach, halfIndex
        );
        const AtmosphericOrderedCloudLayer halfCirrusLayer = selectHalfChordCloudCrossing(
            inputCloudLayers.nearCirrus, inputCloudLayers.farCirrus, rayFrame.observerProjectionMeters,
            startMeters, endMeters, splitAtClosestApproach, halfIndex
        );
        float3 halfSegmentTransmittance = float3(1.0, 1.0, 1.0);
        const float3 halfSegmentRadiance = evaluateAtmosphericShellSegment(
            viewDirectionUnit, sunDirectionUnit, solarLuminosityScale, rayFrame.closestPointMeters,
            rayFrame.impactDistanceSquared, halfSegmentStartMeters, halfSegmentEndMeters, planetRadiusMeters,
            safeScaleHeightMeters, spacingScaleMeters, solarAngularRadiusRadians, optics, sampleCount,
            halfSegmentTransmittance, eclipseGeometry, enableLunarEclipse, enableLocalGroundFog,
            halfCumulusLayer.radiance, halfCumulusLayer.transmittance,
            halfCumulusLayer.active ? halfCumulusLayer.splitRayMeters : -1.0e30,
            halfCirrusLayer.radiance, halfCirrusLayer.transmittance,
            halfCirrusLayer.active ? halfCirrusLayer.splitRayMeters : -1.0e30
        );
        totalRadiance += totalTransmittance * halfSegmentRadiance;
        totalTransmittance *= halfSegmentTransmittance;
        if (max(totalTransmittance.x, max(totalTransmittance.y, totalTransmittance.z)) < 1.0e-7) {
            break;
        }
    }
    viewTransmittance = totalTransmittance;
    return totalRadiance;
}
