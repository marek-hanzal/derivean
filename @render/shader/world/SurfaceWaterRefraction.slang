// Cohesive depth-safe 3D Snell refraction, zero-double-fog pre-aerial-perspective seabed radiance recovery,
// data-driven two-way Beer-Lambert spectral absorption, air-fluid entry Fresnel transmission, and Gordon et al.
// (1988) / Morel & Prieur (1977) fluid-column volume backscatter for Pass 2 translucent fluids (278 lines).
// References: Pope & Fry (1997); Morel & Prieur (1977); Gordon et al. (1988); Mobley (1994);
// Dietrich & Whiting (1989) (docs/credits.md).
#pragma once

#include "world/SurfaceWaterDepthBounds.slang"

static const float defaultAirToFluidRefractiveIndexRatio = 1.0 / 1.333;
static const float maximumRefractionProbeMeters = 12.0;
static const float minimumRefractedDepthMarginMeters = 0.02;
// Fallback visible spectral absorption (m^-1) used strictly when vertex data omits spectral absorption.
static const float3 defaultDielectricFluidAbsorptionPerMeter = float3(0.340, 0.0434, 0.00635);
// Gordon et al. (1988) backscattering coefficients (m^-1) evaluated uniformly with per-fluid absorption: b_b/(a+b_b).
static const float3 shallowShelfBackscatterPerMeter = float3(0.00291, 0.00209, 0.00046);
static const float3 deepBasinBackscatterPerMeter = float3(0.00075, 0.00046, 0.00017);
static const float3 fallbackSeabedAlbedoRgb = float3(0.055, 0.058, 0.052);

struct WaterRefractionResult {
    float3 underwaterWaterLeavingRadianceRgb;
    float3 unrefractedSeabedLinearRadianceRgb;
    float submergedDepthMeters;
};

// Snell's law air-to-fluid refracted light zenith cosine derived from the caller's refractive index ratio.
float evaluateWaterSnellRefractedLightCosine(
    float airLightZenithCosine, float airToFluidRefractiveIndexRatio = defaultAirToFluidRefractiveIndexRatio
) {
    const float clampedCosine = saturate(airLightZenithCosine);
    const float inverseRefractiveIndexSquared = airToFluidRefractiveIndexRatio * airToFluidRefractiveIndexRatio;
    const float sineSquaredAir = max(1.0 - clampedCosine * clampedCosine, 0.0);
    const float criticalCosineSquared = max(1.0 - inverseRefractiveIndexSquared, 0.04);
    return sqrt(max(1.0 - inverseRefractiveIndexSquared * sineSquaredAir, criticalCosineSquared));
}

WaterRefractionResult evaluateWaterRefractionAndVolumeRadiance(
    Sampler2D opaqueSceneColorTexture, Sampler2D opaqueDepthTexture, float4x4 viewProjection,
    float4 viewportOriginAndInverseDepthSize, uint2 viewportSizePixels, float4 projectionNearFarAndOutputFlags,
    float3 cameraLookChartUnit, float2 clipPositionPixels, float3 surfaceOffsetFromEyeMeters, float3 waterNormalUnit,
    float3 radialUpUnit, float3 viewDirectionUnit, float opticalDepthHintMeters, float waterPresenceWeight,
    float3 airTransmittance, float3 airInscatter, float requestedExposure, float3 transmittedSubsurfaceIrradianceRgb,
    float surfaceEntryTransmission, float effectiveRefractedLightCosine, float flashlightDominanceWeight,
    float3 absorptionCoefficientPerMeter = defaultDielectricFluidAbsorptionPerMeter, float channelFlowRegimeWeight = 0.0,
    float bendOuterThalwegFactor = 0.5, float estuaryPlumeTurbidity = 0.0, float confluenceShearFactor = 0.0,
    float passTwoToPassOneHandoff = 0.0,
    float airToFluidRefractiveIndexRatio = defaultAirToFluidRefractiveIndexRatio
) {
    const float3 refractedRayRaw = refract(-viewDirectionUnit, waterNormalUnit, airToFluidRefractiveIndexRatio);
    const float3 refractedRayUnit =
        dot(refractedRayRaw, refractedRayRaw) > 1.0e-6 ? normalize(refractedRayRaw) : -viewDirectionUnit;
    const float refractedDownwardCosine = max(-dot(refractedRayUnit, radialUpUnit), 0.35);
    const bool useLinearHdrPipeline = projectionNearFarAndOutputFlags.z > 0.5;
    const bool hasOpaqueSceneCopies = projectionNearFarAndOutputFlags.w > 0.5;
    const float abyssalClampDepthWeight = smoothstep(48.0, 62.0, opticalDepthHintMeters);
    float underwaterViewPathMeters = 0.0, submergedDepthMeters = 0.0;
    bool hasUnrefractedSolidSeabedSample = false;
    float3 seabedLinearRadianceRgb = float3(0.0, 0.0, 0.0), unrefractedSeabedLinearRadianceRgb = float3(0.0, 0.0, 0.0);

    if (hasOpaqueSceneCopies && abyssalClampDepthWeight < 0.999) {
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
        // Reject fluid-elevation opaque borders (combined-pass 64 m ocean chunks or floating ice at depth ~ 0 m)
        // when the fluid column itself exceeds 0.5 m so partially-solid 2x2 edge blocks never lose volume absorption.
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

        // Foreshorten the 3D Snell refraction probe smoothly across viewport margins, shoreline meniscus feather, and
        // before the -64 m abyssal seabed clamp so grazing/shoreline views never alias refracted & unrefracted floors.
        const float2 currentViewportFraction =
            saturate((screenCoordinate - viewportMinimumCoordinate) / max(viewportExtentCoordinate, inverseDepthSize));
        const float edgeClearance = min(min(currentViewportFraction.x, 1.0 - currentViewportFraction.x),
                                        min(currentViewportFraction.y, 1.0 - currentViewportFraction.y));
        const float shorelineRefractionGate =
            smoothstep(0.01, 0.24, waterPresenceWeight) * smoothstep(0.0, 0.14, rawVerticalDepthMeters);
        float probePathMeters = min(rawVerticalDepthMeters / refractedDownwardCosine, maximumRefractionProbeMeters) *
                                smoothstep(0.0, 0.06, edgeClearance) * shorelineRefractionGate *
                                (1.0 - passTwoToPassOneHandoff) * (1.0 - abyssalClampDepthWeight);
        float3 refractedOffsetFromEyeMeters = surfaceOffsetFromEyeMeters;
        float2 refractedViewportFraction = currentViewportFraction;
        const bool refractedProbeValid = projectViewportBoundedRefractionProbe(
            viewProjection, surfaceOffsetFromEyeMeters, refractedRayUnit, probePathMeters,
            refractedOffsetFromEyeMeters, refractedViewportFraction);

        bool refractedDepthSafe = false;
        float2 refractedScreenCoordinate = screenCoordinate;
        float refractedOpaqueRayDistanceMeters = rawOpaqueRayDistanceMeters;
        float3 refractedDeltaFromWaterMeters = float3(0.0, 0.0, 0.0);
        float refractedHitHeightAboveWaterMeters = 0.0;
        if (refractedProbeValid) {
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

            const bool needsDistinctUnrefractedSeabed =
                (waterPresenceWeight < 0.999) || (rawVerticalDepthMeters < 0.18) || (passTwoToPassOneHandoff > 1.0e-4);
            if (needsDistinctUnrefractedSeabed && refractedDepthSafe && rawSampleHitSolid) {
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

    const float clampedChannelFlowWeight = saturate(channelFlowRegimeWeight);
    const float bendAbsorptionScale =
        lerp(1.0, lerp(0.84, 1.18, saturate(bendOuterThalwegFactor)), clampedChannelFlowWeight);
    const float turbidityLoad = saturate(estuaryPlumeTurbidity + 0.30 * confluenceShearFactor);
    const float3 safeAbsorptionPerMeter = max(absorptionCoefficientPerMeter, float3(1.0e-4, 1.0e-4, 1.0e-4));
    const float3 effectiveAbsorptionPerMeter = safeAbsorptionPerMeter * (bendAbsorptionScale + 0.42 * turbidityLoad);

    const float resolvedOpticalDepthMeters =
        lerp(submergedDepthMeters, max(submergedDepthMeters, opticalDepthHintMeters), abyssalClampDepthWeight);
    const float resolvedViewPathMeters = lerp(underwaterViewPathMeters,
        max(underwaterViewPathMeters, resolvedOpticalDepthMeters / refractedDownwardCosine), abyssalClampDepthWeight);
    const float criticalLightCosine = sqrt(max(1.0 - airToFluidRefractiveIndexRatio * airToFluidRefractiveIndexRatio, 0.04));
    const float celestialDownwardPathMeters =
        resolvedOpticalDepthMeters / max(effectiveRefractedLightCosine, criticalLightCosine);
    const float downwardLightPathMeters =
        lerp(celestialDownwardPathMeters, resolvedViewPathMeters, saturate(flashlightDominanceWeight));
    const float totalOpticalPathMeters = min(resolvedViewPathMeters + downwardLightPathMeters, 2.0e4);
    const float3 twoWayTransmittance = exp(-effectiveAbsorptionPerMeter * totalOpticalPathMeters);

    const float volumeScatterDepthMeters = max(resolvedOpticalDepthMeters, max(opticalDepthHintMeters, 0.0));
    const float depthTransition = 1.0 - exp(-volumeScatterDepthMeters / 35.0);
    // Unified Gordon et al. (1988) radiative-transfer volume reflectance b_b / (a + b_b) driven directly by the
    // fluid's spectral absorption and suspended-sediment turbidity (zero refracted/unrefracted floor mixing!).
    const float3 clearBackscatterPerMeter =
        lerp(shallowShelfBackscatterPerMeter, deepBasinBackscatterPerMeter, depthTransition);
    const float3 particulateBackscatterPerMeter =
        float3(0.042, 0.040, 0.028) * turbidityLoad + float3(0.006, 0.006, 0.006) * clampedChannelFlowWeight;
    const float3 totalBackscatterPerMeter = clearBackscatterPerMeter + particulateBackscatterPerMeter;
    const float3 volumeScatterAlbedoRgb =
        totalBackscatterPerMeter / max(safeAbsorptionPerMeter + totalBackscatterPerMeter, float3(1.0e-4, 1.0e-4, 1.0e-4));
    const float3 volumeScatterRadianceRgb = volumeScatterAlbedoRgb * transmittedSubsurfaceIrradianceRgb;
    const float3 resolvedSeabedRadianceRgb = lerp(seabedLinearRadianceRgb, volumeScatterRadianceRgb, abyssalClampDepthWeight);

    float3 underwaterRadianceRgb = twoWayTransmittance * resolvedSeabedRadianceRgb +
                                   (float3(1.0, 1.0, 1.0) - twoWayTransmittance) * volumeScatterRadianceRgb;
    if (passTwoToPassOneHandoff > 1.0e-4) {
        const float3 analyticTransmittance =
            exp(-effectiveAbsorptionPerMeter * min(2.0 * volumeScatterDepthMeters, 2.0e4));
        const float3 rawAnalyticSeabedRgb = hasUnrefractedSolidSeabedSample
            ? (unrefractedSeabedLinearRadianceRgb * surfaceEntryTransmission)
            : (fallbackSeabedAlbedoRgb * transmittedSubsurfaceIrradianceRgb);
        const float3 analyticSeabedRgb = lerp(rawAnalyticSeabedRgb, volumeScatterRadianceRgb, abyssalClampDepthWeight);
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
