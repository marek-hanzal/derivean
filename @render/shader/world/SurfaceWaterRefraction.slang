// Depth-safe 3D Snell refraction, zero-double-fog pre-aerial-perspective seabed radiance recovery,
// two-way Pope & Fry (1997) Beer-Lambert spectral absorption, air-water entry Fresnel transmission,
// and Morel & Prieur (1977) / Gordon et al. (1988) water-column volume backscatter for Pass 2 translucent water.
// References: Pope & Fry (1997); Morel & Prieur (1977); Gordon et al. (1988); Mobley (1994) (docs/credits.md).
#pragma once

#include "world/SurfaceWaterDepthBounds.slang"

static const float airToWaterRefractiveIndexRatio = 1.0 / 1.333;
static const float inverseWaterRefractiveIndexSquared = airToWaterRefractiveIndexRatio * airToWaterRefractiveIndexRatio;
static const float maximumRefractionProbeMeters = 12.0;
static const float minimumRefractedDepthMarginMeters = 0.02;
static const float3 popeFryAbsorptionPerMeter = float3(0.340, 0.0434, 0.00635);
static const float3 shallowShelfVolumeScatterAlbedoRgb = float3(0.0085, 0.0460, 0.0680);
static const float3 deepOceanVolumeScatterAlbedoRgb = float3(0.0022, 0.0105, 0.0260);
static const float3 fallbackSeabedAlbedoRgb = float3(0.055, 0.058, 0.052);

struct WaterRefractionResult {
    float3 underwaterWaterLeavingRadianceRgb;
    float3 unrefractedSeabedLinearRadianceRgb;
    float submergedDepthMeters;
};

// Snell's law air-to-water refracted light zenith cosine (n_air = 1.0, n_water = 1.333 -> critical floor 0.66).
float evaluateWaterSnellRefractedLightCosine(float airLightZenithCosine) {
    const float clampedCosine = saturate(airLightZenithCosine);
    const float sineSquaredAir = max(1.0 - clampedCosine * clampedCosine, 0.0);
    return sqrt(max(1.0 - inverseWaterRefractiveIndexSquared * sineSquaredAir, 0.4356));
}

WaterRefractionResult evaluateWaterRefractionAndVolumeRadiance(
    Sampler2D opaqueSceneColorTexture, Sampler2D opaqueDepthTexture, float4x4 viewProjection,
    float4 viewportOriginAndInverseDepthSize, uint2 viewportSizePixels, float4 projectionNearFarAndOutputFlags,
    float3 cameraLookChartUnit, float2 clipPositionPixels, float3 surfaceOffsetFromEyeMeters, float3 waterNormalUnit,
    float3 radialUpUnit, float3 viewDirectionUnit, float opticalDepthHintMeters, float waterPresenceWeight,
    float3 airTransmittance, float3 airInscatter, float requestedExposure, float3 transmittedSubsurfaceIrradianceRgb,
    float surfaceEntryTransmission, float effectiveRefractedLightCosine, float flashlightDominanceWeight,
    float passTwoToPassOneHandoff = 0.0
) {
    const float3 refractedRayRaw = refract(-viewDirectionUnit, waterNormalUnit, airToWaterRefractiveIndexRatio);
    const float3 refractedRayUnit = dot(refractedRayRaw, refractedRayRaw) > 1.0e-6 ? normalize(refractedRayRaw) : -viewDirectionUnit;
    const float refractedDownwardCosine = max(-dot(refractedRayUnit, radialUpUnit), 0.35);
    const bool useLinearHdrPipeline = projectionNearFarAndOutputFlags.z > 0.5;
    const bool hasOpaqueSceneCopies = projectionNearFarAndOutputFlags.w > 0.5;
    float underwaterViewPathMeters = 0.0, submergedDepthMeters = 0.0;
    bool hasUnrefractedSolidSeabedSample = false;
    float3 seabedLinearRadianceRgb = float3(0.0, 0.0, 0.0), unrefractedSeabedLinearRadianceRgb = float3(0.0, 0.0, 0.0);

    if (hasOpaqueSceneCopies) {
        const float nearPlaneMeters = max(projectionNearFarAndOutputFlags.x, 0.01);
        const float farPlaneMeters = max(projectionNearFarAndOutputFlags.y, nearPlaneMeters + 1.0);
        const float2 inverseDepthSize = viewportOriginAndInverseDepthSize.zw;
        const float2 viewportMinimumCoordinate = saturate(viewportOriginAndInverseDepthSize.xy * inverseDepthSize);
        const float2 viewportExtentCoordinate =
            (viewportSizePixels.x > 0u && viewportSizePixels.y > 0u)
                ? (float2(float(viewportSizePixels.x), float(viewportSizePixels.y)) * inverseDepthSize)
                : max(float2(1.0, 1.0) - viewportMinimumCoordinate, inverseDepthSize);
        const float2 viewportMaximumCoordinate =
            min(viewportMinimumCoordinate + viewportExtentCoordinate, float2(1.0, 1.0));
        // Half a texel of the half-resolution opaque copy texture equals one full-resolution pixel.
        const float2 halfTexelMargin = inverseDepthSize;
        const float2 clampedMinimumCoordinate = min(viewportMinimumCoordinate + halfTexelMargin, viewportMaximumCoordinate);
        const float2 clampedMaximumCoordinate = max(viewportMaximumCoordinate - halfTexelMargin, clampedMinimumCoordinate);

        const float2 screenCoordinate =
            clamp(clipPositionPixels * inverseDepthSize, clampedMinimumCoordinate, clampedMaximumCoordinate);
        const float waterRayDistanceMeters = max(length(surfaceOffsetFromEyeMeters), 1.0e-4);
        const float3 eyeRayUnit = surfaceOffsetFromEyeMeters / waterRayDistanceMeters;
        const float eyeRayLookCosine = max(dot(eyeRayUnit, cameraLookChartUnit), 1.0e-4);
        const float2 rawDepthBounds = opaqueDepthTexture.SampleLevel(screenCoordinate, 0.0).rg;
        const float rawNearOpaqueRayDistanceMeters = reconstructRayDistanceFromReversedZDepth(
            rawDepthBounds.r, nearPlaneMeters, farPlaneMeters, eyeRayLookCosine);
        const float rawFarOpaqueRayDistanceMeters = reconstructRayDistanceFromReversedZDepth(
            rawDepthBounds.g, nearPlaneMeters, farPlaneMeters, eyeRayLookCosine);
        const float rawNearVerticalDepthMeters =
            max(-dot(eyeRayUnit * rawNearOpaqueRayDistanceMeters - surfaceOffsetFromEyeMeters, radialUpUnit), 0.0);
        const float rawFarVerticalDepthMeters =
            max(-dot(eyeRayUnit * rawFarOpaqueRayDistanceMeters - surfaceOffsetFromEyeMeters, radialUpUnit), 0.0);
        // Reject water-elevation opaque borders (combined-pass 64 m ocean chunks or floating sea ice at depth ~ 0 m)
        // when the water column itself exceeds 0.5 m so partially-solid 2x2 edge blocks never lose volume absorption.
        const float minimumBorderSeabedDepthMeters =
            (opticalDepthHintMeters > 0.5 && waterPresenceWeight > 0.99) ? 0.08 : 0.0;
        const bool rawNearSampleHitSolid = (rawNearOpaqueRayDistanceMeters >= waterRayDistanceMeters - 0.05) &&
                                           (rawNearOpaqueRayDistanceMeters < farPlaneMeters * 0.98) &&
                                           (rawNearVerticalDepthMeters >= minimumBorderSeabedDepthMeters);
        const bool rawFarSampleHitSolid = (rawFarOpaqueRayDistanceMeters >= waterRayDistanceMeters - 0.05) &&
                                          (rawFarOpaqueRayDistanceMeters < farPlaneMeters * 0.98) &&
                                          (rawFarVerticalDepthMeters >= minimumBorderSeabedDepthMeters);
        const float subBlockFarWeight =
            computeSubBlockFarDepthWeight(clipPositionPixels, viewProjection, eyeRayUnit, radialUpUnit);
        const float rawOpaqueRayDistanceMeters =
            (rawNearSampleHitSolid && rawFarSampleHitSolid)
                ? lerp(rawNearOpaqueRayDistanceMeters, rawFarOpaqueRayDistanceMeters, subBlockFarWeight)
                : (rawFarSampleHitSolid ? rawFarOpaqueRayDistanceMeters : rawNearOpaqueRayDistanceMeters);
        const bool rawSampleHitSolid = rawFarSampleHitSolid || rawNearSampleHitSolid;
        const float rawUnderwaterViewPathMeters = max(rawOpaqueRayDistanceMeters - waterRayDistanceMeters, 0.0);
        const float rawVerticalDepthMeters = rawSampleHitSolid
            ? ((rawNearSampleHitSolid && rawFarSampleHitSolid)
                   ? lerp(rawNearVerticalDepthMeters, rawFarVerticalDepthMeters, subBlockFarWeight)
                   : (rawFarSampleHitSolid ? rawFarVerticalDepthMeters : rawNearVerticalDepthMeters))
            : max(opticalDepthHintMeters, 0.0);

        // Foreshorten the 3D Snell refraction probe along the underwater ray and feather smoothly to 0 over a 4%
        // viewport edge margin so refracted taps never pop at screen borders or waste texture fetches off-screen.
        const float2 currentViewportFraction =
            saturate((screenCoordinate - viewportMinimumCoordinate) / max(viewportExtentCoordinate, inverseDepthSize));
        const float edgeClearance = min(min(currentViewportFraction.x, 1.0 - currentViewportFraction.x),
                                        min(currentViewportFraction.y, 1.0 - currentViewportFraction.y));
        const float probePathMeters = min(rawVerticalDepthMeters / refractedDownwardCosine, maximumRefractionProbeMeters) *
                                      smoothstep(0.0, 0.04, edgeClearance) * (1.0 - passTwoToPassOneHandoff);
        const float3 refractedOffsetFromEyeMeters = surfaceOffsetFromEyeMeters + refractedRayUnit * probePathMeters;
        const float4 refractedClip = mul(viewProjection, float4(refractedOffsetFromEyeMeters, 1.0));
        const float2 refractedNormalizedDevice = refractedClip.xy / max(abs(refractedClip.w), 1.0e-5);
        const float2 refractedViewportFraction =
            float2(0.5 + 0.5 * refractedNormalizedDevice.x, 0.5 - 0.5 * refractedNormalizedDevice.y);
        const bool refractedInViewport =
            all(refractedViewportFraction >= float2(0.0, 0.0)) && all(refractedViewportFraction <= float2(1.0, 1.0));

        bool refractedDepthSafe = false;
        float2 refractedScreenCoordinate = screenCoordinate;
        float refractedOpaqueRayDistanceMeters = rawOpaqueRayDistanceMeters;
        float3 refractedDeltaFromWaterMeters = float3(0.0, 0.0, 0.0);
        float refractedHitHeightAboveWaterMeters = 0.0;
        if (probePathMeters > 1.0e-4 && refractedInViewport && refractedClip.w > 0.0) {
            refractedScreenCoordinate = clamp(viewportMinimumCoordinate + refractedViewportFraction * viewportExtentCoordinate,
                                              clampedMinimumCoordinate, clampedMaximumCoordinate);
            const float2 refractedPixelPosition = refractedScreenCoordinate / max(inverseDepthSize, float2(1.0e-6, 1.0e-6));
            const uint2 rawDepthBlock = uint2(max(clipPositionPixels, float2(0.0, 0.0))) >> 1u;
            const uint2 refractedDepthBlock = uint2(max(refractedPixelPosition, float2(0.0, 0.0))) >> 1u;
            if (any(refractedDepthBlock != rawDepthBlock)) {
                const float3 refractedEyeRayUnit =
                    refractedOffsetFromEyeMeters / max(length(refractedOffsetFromEyeMeters), 1.0e-4);
                const float refractedRayLookCosine = max(dot(refractedEyeRayUnit, cameraLookChartUnit), 1.0e-4);
                // Validate .r (closest reversed-Z depth) so foreground rock/shoreline/ice never bleeds into refracted taps.
                const float2 refractedDepthBounds = opaqueDepthTexture.SampleLevel(refractedScreenCoordinate, 0.0).rg;
                const float refractedNearOpaqueRayDistanceMeters = reconstructRayDistanceFromReversedZDepth(
                    refractedDepthBounds.r, nearPlaneMeters, farPlaneMeters, refractedRayLookCosine);
                const float refractedNearHeightAboveWaterMeters =
                    dot(refractedEyeRayUnit * refractedNearOpaqueRayDistanceMeters - surfaceOffsetFromEyeMeters,
                        radialUpUnit);
                const bool refractedNearForegroundSafe =
                    (refractedNearOpaqueRayDistanceMeters > nearPlaneMeters) &&
                    (refractedNearOpaqueRayDistanceMeters < farPlaneMeters * 0.98) &&
                    (refractedNearHeightAboveWaterMeters < -minimumRefractedDepthMarginMeters);
                if (refractedNearForegroundSafe) {
                    const float refractedFarOpaqueRayDistanceMeters = reconstructRayDistanceFromReversedZDepth(
                        refractedDepthBounds.g, nearPlaneMeters, farPlaneMeters, refractedRayLookCosine);
                    const float refractedSubBlockFarWeight = computeSubBlockFarDepthWeight(
                        refractedPixelPosition, viewProjection, refractedEyeRayUnit, radialUpUnit);
                    refractedOpaqueRayDistanceMeters =
                        (refractedFarOpaqueRayDistanceMeters < farPlaneMeters * 0.98)
                            ? lerp(refractedNearOpaqueRayDistanceMeters, refractedFarOpaqueRayDistanceMeters,
                                   refractedSubBlockFarWeight)
                            : refractedNearOpaqueRayDistanceMeters;
                    refractedDeltaFromWaterMeters =
                        refractedEyeRayUnit * refractedOpaqueRayDistanceMeters - surfaceOffsetFromEyeMeters;
                    refractedHitHeightAboveWaterMeters = dot(refractedDeltaFromWaterMeters, radialUpUnit);
                    refractedDepthSafe = (refractedHitHeightAboveWaterMeters < -minimumRefractedDepthMarginMeters) &&
                                         (dot(refractedDeltaFromWaterMeters, refractedRayUnit) > 0.0);
                }
            }
        }

        const float2 selectedSampleCoordinate = refractedDepthSafe ? refractedScreenCoordinate : screenCoordinate;
        const float selectedOpaqueRayDistanceMeters =
            refractedDepthSafe ? refractedOpaqueRayDistanceMeters : rawOpaqueRayDistanceMeters;
        submergedDepthMeters = refractedDepthSafe ? max(-refractedHitHeightAboveWaterMeters, 0.0) : rawVerticalDepthMeters;
        const float snellEstimatedViewPathMeters = submergedDepthMeters / refractedDownwardCosine;
        const float measuredUnderwaterPathMeters =
            refractedDepthSafe ? length(refractedDeltaFromWaterMeters) : rawUnderwaterViewPathMeters;
        underwaterViewPathMeters = (refractedDepthSafe || rawSampleHitSolid)
            ? ((submergedDepthMeters > 1.0e-4)
                   ? min(measuredUnderwaterPathMeters, snellEstimatedViewPathMeters)
                   : measuredUnderwaterPathMeters)
            : snellEstimatedViewPathMeters;

        if (!rawSampleHitSolid && !refractedDepthSafe) {
            seabedLinearRadianceRgb = fallbackSeabedAlbedoRgb * transmittedSubsurfaceIrradianceRgb;
            unrefractedSeabedLinearRadianceRgb = seabedLinearRadianceRgb;
        } else {
            float3 seabedAirTransmittance = airTransmittance;
            float3 seabedAirInscatter = airInscatter;
            evaluateExtendedSeabedAerialPerspective(airTransmittance, airInscatter, waterRayDistanceMeters,
                                                    selectedOpaqueRayDistanceMeters, seabedAirTransmittance,
                                                    seabedAirInscatter);
            const float3 sampledOpaqueRgb = opaqueSceneColorTexture.SampleLevel(selectedSampleCoordinate, 0.0).rgb;
            const float3 recoveredSeabedRadianceRgb = recoverPreAerialPerspectiveSeabedRadianceRgb(
                sampledOpaqueRgb, seabedAirTransmittance, seabedAirInscatter, requestedExposure, useLinearHdrPipeline);
            seabedLinearRadianceRgb = recoveredSeabedRadianceRgb * surfaceEntryTransmission;
            hasUnrefractedSolidSeabedSample = rawSampleHitSolid;

            if (waterPresenceWeight < 1.0 && refractedDepthSafe && rawSampleHitSolid) {
                float3 rawAirTransmittance = airTransmittance;
                float3 rawAirInscatter = airInscatter;
                evaluateExtendedSeabedAerialPerspective(airTransmittance, airInscatter, waterRayDistanceMeters,
                                                        rawOpaqueRayDistanceMeters, rawAirTransmittance,
                                                        rawAirInscatter);
                const float3 unrefractedOpaqueRgb = opaqueSceneColorTexture.SampleLevel(screenCoordinate, 0.0).rgb;
                unrefractedSeabedLinearRadianceRgb = recoverPreAerialPerspectiveSeabedRadianceRgb(
                    unrefractedOpaqueRgb, rawAirTransmittance, rawAirInscatter, requestedExposure, useLinearHdrPipeline);
            } else {
                unrefractedSeabedLinearRadianceRgb = recoveredSeabedRadianceRgb;
            }
        }
    } else {
        submergedDepthMeters = max(opticalDepthHintMeters, 0.0);
        underwaterViewPathMeters = submergedDepthMeters / refractedDownwardCosine;
        seabedLinearRadianceRgb = fallbackSeabedAlbedoRgb * transmittedSubsurfaceIrradianceRgb;
        unrefractedSeabedLinearRadianceRgb = seabedLinearRadianceRgb;
    }

    const float abyssalClampDepthWeight = smoothstep(48.0, 62.0, opticalDepthHintMeters);
    const float resolvedOpticalDepthMeters =
        lerp(submergedDepthMeters, max(submergedDepthMeters, opticalDepthHintMeters), abyssalClampDepthWeight);
    const float resolvedViewPathMeters = lerp(underwaterViewPathMeters,
        max(underwaterViewPathMeters, resolvedOpticalDepthMeters / refractedDownwardCosine), abyssalClampDepthWeight);
    const float celestialDownwardPathMeters = resolvedOpticalDepthMeters / max(effectiveRefractedLightCosine, 0.66);
    const float downwardLightPathMeters =
        lerp(celestialDownwardPathMeters, resolvedViewPathMeters, saturate(flashlightDominanceWeight));
    const float totalOpticalPathMeters = min(resolvedViewPathMeters + downwardLightPathMeters, 2.0e4);
    const float3 twoWayTransmittance = exp(-popeFryAbsorptionPerMeter * totalOpticalPathMeters);

    const float volumeScatterDepthMeters = max(resolvedOpticalDepthMeters, max(opticalDepthHintMeters, 0.0));
    const float depthTransition = 1.0 - exp(-volumeScatterDepthMeters / 35.0);
    const float3 volumeScatterAlbedoRgb =
        lerp(shallowShelfVolumeScatterAlbedoRgb, deepOceanVolumeScatterAlbedoRgb, depthTransition);
    const float3 volumeScatterRadianceRgb = volumeScatterAlbedoRgb * transmittedSubsurfaceIrradianceRgb;

    float3 underwaterRadianceRgb = twoWayTransmittance * seabedLinearRadianceRgb +
                                   (float3(1.0, 1.0, 1.0) - twoWayTransmittance) * volumeScatterRadianceRgb;
    if (passTwoToPassOneHandoff > 1.0e-4) {
        const float3 analyticTransmittance = exp(-popeFryAbsorptionPerMeter * min(2.0 * volumeScatterDepthMeters, 2.0e4));
        const float3 fallbackColumnSeabedRgb = fallbackSeabedAlbedoRgb * transmittedSubsurfaceIrradianceRgb;
        const float3 baseSeabedRgb =
            hasUnrefractedSolidSeabedSample ? (unrefractedSeabedLinearRadianceRgb * surfaceEntryTransmission) : fallbackColumnSeabedRgb;
        const float3 analyticSeabedRgb = lerp(baseSeabedRgb, fallbackColumnSeabedRgb, smoothstep(8.0, 40.0, opticalDepthHintMeters));
        const float3 analyticRadianceRgb =
            analyticTransmittance * analyticSeabedRgb + (float3(1.0, 1.0, 1.0) - analyticTransmittance) * volumeScatterRadianceRgb;
        underwaterRadianceRgb = lerp(underwaterRadianceRgb, analyticRadianceRgb, passTwoToPassOneHandoff);
    }

    WaterRefractionResult result;
    result.underwaterWaterLeavingRadianceRgb = underwaterRadianceRgb;
    result.unrefractedSeabedLinearRadianceRgb = unrefractedSeabedLinearRadianceRgb;
    result.submergedDepthMeters = submergedDepthMeters;
    return result;
}
