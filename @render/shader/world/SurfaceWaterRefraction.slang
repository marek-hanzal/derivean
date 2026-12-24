// Depth-safe 3D Snell refraction, zero-double-fog pre-aerial-perspective seabed radiance recovery,
// two-way Pope & Fry (1997) Beer-Lambert spectral absorption, air-water entry Fresnel transmission,
// and Morel & Prieur (1977) / Gordon et al. (1988) water-column volume backscatter for Pass 2 translucent water.
// References: Pope & Fry (1997); Morel & Prieur (1977); Gordon et al. (1988); Mobley (1994) (docs/credits.md).
#pragma once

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
};

// Reconstructs exact linear Euclidean ray distance from the reversed-Z opaque depth copy
// (matching VolumetricPlume.frag.slang reversed-Z inversion identically).
float reconstructOpaqueSceneRayDistanceMeters(
    Sampler2D opaqueDepthTexture, float2 sampleCoordinate, float nearPlaneMeters, float farPlaneMeters,
    float rayLookCosine
) {
    const float safeNearPlaneMeters = max(nearPlaneMeters, 0.01);
    const float safeFarPlaneMeters = max(farPlaneMeters, safeNearPlaneMeters + 1.0);
    const float sceneDepthReversedZ = opaqueDepthTexture.SampleLevel(sampleCoordinate, 0.0).r;
    const float linearViewDepthMeters =
        (safeFarPlaneMeters * safeNearPlaneMeters) /
        max(safeNearPlaneMeters + sceneDepthReversedZ * (safeFarPlaneMeters - safeNearPlaneMeters), 1.0e-6);
    return linearViewDepthMeters / max(rayLookCosine, 1.0e-4);
}

// Snell's law air-to-water refracted light zenith cosine (n_air = 1.0, n_water = 1.333 -> critical floor 0.66).
float evaluateWaterSnellRefractedLightCosine(float airLightZenithCosine) {
    const float clampedCosine = saturate(airLightZenithCosine);
    const float sineSquaredAir = max(1.0 - clampedCosine * clampedCosine, 0.0);
    return sqrt(max(1.0 - inverseWaterRefractiveIndexSquared * sineSquaredAir, 0.4356));
}

// Analytically extends homogeneous near-ground aerial perspective from eye-to-water distance to eye-to-seabed
// distance so Pass 1 atmospheric extinction & inscatter accrued across the submerged segment (especially in
// dense 92-bar Venusian/Hadean atmospheres) are inverted cleanly without a second atmospheric raymarch.
void evaluateExtendedSeabedAerialPerspective(
    float3 waterAirTransmittance, float3 waterAirInscatter, float waterRayDistanceMeters,
    float opaqueRayDistanceMeters, out float3 seabedAirTransmittanceOut, out float3 seabedAirInscatterOut
) {
    if (opaqueRayDistanceMeters <= waterRayDistanceMeters + 0.5 || waterRayDistanceMeters < 0.25) {
        seabedAirTransmittanceOut = waterAirTransmittance;
        seabedAirInscatterOut = waterAirInscatter;
        return;
    }
    const float distanceRatio = clamp(opaqueRayDistanceMeters / waterRayDistanceMeters, 1.0, 64.0);
    const float3 safeWaterTransmittance = clamp(waterAirTransmittance, float3(1.0e-4, 1.0e-4, 1.0e-4), float3(1.0, 1.0, 1.0));
    const float3 extendedTransmittance = exp(log(safeWaterTransmittance) * distanceRatio);
    const float3 waterAbsorptance = float3(1.0, 1.0, 1.0) - safeWaterTransmittance;
    const float3 extendedAbsorptance = float3(1.0, 1.0, 1.0) - extendedTransmittance;
    const float3 inscatterRatio = float3(
        waterAbsorptance.r > 1.0e-3 ? (extendedAbsorptance.r / waterAbsorptance.r) : distanceRatio,
        waterAbsorptance.g > 1.0e-3 ? (extendedAbsorptance.g / waterAbsorptance.g) : distanceRatio,
        waterAbsorptance.b > 1.0e-3 ? (extendedAbsorptance.b / waterAbsorptance.b) : distanceRatio
    );
    seabedAirTransmittanceOut = extendedTransmittance;
    seabedAirInscatterOut = waterAirInscatter * inscatterRatio;
}

float3 recoverPreAerialPerspectiveSeabedRadianceRgb(
    float3 sampledOpaqueRgb, float3 seabedAirTransmittance, float3 seabedAirInscatter, float requestedExposure,
    bool useLinearHdrPipeline
) {
    const float cameraExposure = requestedExposure > 0.0 ? requestedExposure : 0.94;
    const float3 linearOpaqueCopyRadiance = useLinearHdrPipeline
        ? (max(sampledOpaqueRgb, float3(0.0, 0.0, 0.0)) / cameraExposure)
        : (pow(saturate(sampledOpaqueRgb), float3(2.2, 2.2, 2.2)) / cameraExposure);
    const float3 recoveredRadiance =
        (linearOpaqueCopyRadiance - seabedAirInscatter) / max(seabedAirTransmittance, float3(0.02, 0.02, 0.02));
    return clamp(recoveredRadiance, float3(0.0, 0.0, 0.0), float3(65000.0, 65000.0, 65000.0));
}

WaterRefractionResult evaluateWaterRefractionAndVolumeRadiance(
    Sampler2D opaqueSceneColorTexture, Sampler2D opaqueDepthTexture, float4x4 viewProjection,
    float4 viewportOriginAndInverseDepthSize, uint2 viewportSizePixels, float4 projectionNearFarAndOutputFlags,
    float3 cameraLookChartUnit, float2 clipPositionPixels, float3 surfaceOffsetFromEyeMeters, float3 waterNormalUnit,
    float3 radialUpUnit, float3 viewDirectionUnit, float opticalDepthHintMeters, float waterPresenceWeight,
    float3 airTransmittance, float3 airInscatter, float requestedExposure, float3 transmittedSubsurfaceIrradianceRgb,
    float surfaceEntryTransmission, float effectiveRefractedLightCosine, float flashlightDominanceWeight
) {
    const float3 refractedRayRaw = refract(-viewDirectionUnit, waterNormalUnit, airToWaterRefractiveIndexRatio);
    const float3 refractedRayUnit =
        dot(refractedRayRaw, refractedRayRaw) > 1.0e-6 ? normalize(refractedRayRaw) : -viewDirectionUnit;
    const float refractedDownwardCosine = max(-dot(refractedRayUnit, radialUpUnit), 0.35);
    const bool useLinearHdrPipeline = projectionNearFarAndOutputFlags.z > 0.5;
    const bool hasOpaqueSceneCopies = projectionNearFarAndOutputFlags.w > 0.5;

    float underwaterViewPathMeters = 0.0;
    float submergedDepthMeters = 0.0;
    float3 seabedLinearRadianceRgb = float3(0.0, 0.0, 0.0);
    float3 unrefractedSeabedLinearRadianceRgb = float3(0.0, 0.0, 0.0);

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
        const float rawOpaqueRayDistanceMeters = reconstructOpaqueSceneRayDistanceMeters(
            opaqueDepthTexture, screenCoordinate, nearPlaneMeters, farPlaneMeters, eyeRayLookCosine
        );
        const bool rawHitBehindWater = rawOpaqueRayDistanceMeters >= waterRayDistanceMeters - 0.05;
        const bool rawSampleHitSolid = rawHitBehindWater && (rawOpaqueRayDistanceMeters < farPlaneMeters * 0.98);
        const float rawUnderwaterViewPathMeters = max(rawOpaqueRayDistanceMeters - waterRayDistanceMeters, 0.0);
        const float3 rawHitOffsetFromEyeMeters = eyeRayUnit * rawOpaqueRayDistanceMeters;
        const float rawVerticalDepthMeters = rawSampleHitSolid
            ? max(-dot(rawHitOffsetFromEyeMeters - surfaceOffsetFromEyeMeters, radialUpUnit), 0.0)
            : max(opticalDepthHintMeters, 0.0);

        // Foreshorten the 3D Snell refraction probe along the underwater ray and feather smoothly to 0 over a 4%
        // viewport edge margin so refracted taps never pop at screen borders or waste texture fetches off-screen.
        const float2 currentViewportFraction =
            saturate((screenCoordinate - viewportMinimumCoordinate) / max(viewportExtentCoordinate, inverseDepthSize));
        const float edgeClearance = min(
            min(currentViewportFraction.x, 1.0 - currentViewportFraction.x),
            min(currentViewportFraction.y, 1.0 - currentViewportFraction.y)
        );
        const float probePathMeters =
            min(rawVerticalDepthMeters / refractedDownwardCosine, maximumRefractionProbeMeters) *
            smoothstep(0.0, 0.04, edgeClearance);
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
            const float3 refractedEyeRayUnit = refractedOffsetFromEyeMeters / max(length(refractedOffsetFromEyeMeters), 1.0e-4);
            const float refractedRayLookCosine = max(dot(refractedEyeRayUnit, cameraLookChartUnit), 1.0e-4);
            refractedOpaqueRayDistanceMeters = reconstructOpaqueSceneRayDistanceMeters(
                opaqueDepthTexture, refractedScreenCoordinate, nearPlaneMeters, farPlaneMeters, refractedRayLookCosine);
            refractedDeltaFromWaterMeters = refractedEyeRayUnit * refractedOpaqueRayDistanceMeters - surfaceOffsetFromEyeMeters;
            refractedHitHeightAboveWaterMeters = dot(refractedDeltaFromWaterMeters, radialUpUnit);
            refractedDepthSafe = (refractedOpaqueRayDistanceMeters > nearPlaneMeters) &&
                (refractedOpaqueRayDistanceMeters < farPlaneMeters * 0.98) &&
                (refractedHitHeightAboveWaterMeters < -minimumRefractedDepthMarginMeters) &&
                (dot(refractedDeltaFromWaterMeters, refractedRayUnit) > 0.0);
        }

        const float2 selectedSampleCoordinate = refractedDepthSafe ? refractedScreenCoordinate : screenCoordinate;
        const float selectedOpaqueRayDistanceMeters =
            refractedDepthSafe ? refractedOpaqueRayDistanceMeters : rawOpaqueRayDistanceMeters;
        if (refractedDepthSafe) {
            underwaterViewPathMeters = length(refractedDeltaFromWaterMeters);
            submergedDepthMeters = max(-refractedHitHeightAboveWaterMeters, 0.0);
        } else {
            submergedDepthMeters = rawVerticalDepthMeters;
            const float snellEstimatedViewPathMeters = submergedDepthMeters / refractedDownwardCosine;
            underwaterViewPathMeters = rawSampleHitSolid
                ? ((submergedDepthMeters > 1.0e-4)
                       ? min(rawUnderwaterViewPathMeters, snellEstimatedViewPathMeters)
                       : rawUnderwaterViewPathMeters)
                : snellEstimatedViewPathMeters;
        }

        if (!rawSampleHitSolid && !refractedDepthSafe) {
            seabedLinearRadianceRgb = fallbackSeabedAlbedoRgb * transmittedSubsurfaceIrradianceRgb;
            unrefractedSeabedLinearRadianceRgb = seabedLinearRadianceRgb;
        } else {
            float3 seabedAirTransmittance = airTransmittance;
            float3 seabedAirInscatter = airInscatter;
            evaluateExtendedSeabedAerialPerspective(
                airTransmittance, airInscatter, waterRayDistanceMeters, selectedOpaqueRayDistanceMeters,
                seabedAirTransmittance, seabedAirInscatter
            );
            const float3 sampledOpaqueRgb = opaqueSceneColorTexture.SampleLevel(selectedSampleCoordinate, 0.0).rgb;
            const float3 recoveredSeabedRadianceRgb = recoverPreAerialPerspectiveSeabedRadianceRgb(
                sampledOpaqueRgb, seabedAirTransmittance, seabedAirInscatter, requestedExposure, useLinearHdrPipeline
            );
            seabedLinearRadianceRgb = recoveredSeabedRadianceRgb * surfaceEntryTransmission;

            if (waterPresenceWeight < 1.0 && refractedDepthSafe && rawSampleHitSolid) {
                float3 rawAirTransmittance = airTransmittance;
                float3 rawAirInscatter = airInscatter;
                evaluateExtendedSeabedAerialPerspective(
                    airTransmittance, airInscatter, waterRayDistanceMeters,
                    rawSampleHitSolid ? rawOpaqueRayDistanceMeters : waterRayDistanceMeters,
                    rawAirTransmittance, rawAirInscatter
                );
                const float3 unrefractedOpaqueRgb = opaqueSceneColorTexture.SampleLevel(screenCoordinate, 0.0).rgb;
                unrefractedSeabedLinearRadianceRgb = recoverPreAerialPerspectiveSeabedRadianceRgb(
                    unrefractedOpaqueRgb, rawAirTransmittance, rawAirInscatter, requestedExposure, useLinearHdrPipeline
                );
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

    const float celestialDownwardPathMeters = submergedDepthMeters / max(effectiveRefractedLightCosine, 0.66);
    const float downwardLightPathMeters =
        lerp(celestialDownwardPathMeters, underwaterViewPathMeters, saturate(flashlightDominanceWeight));
    const float totalOpticalPathMeters = min(underwaterViewPathMeters + downwardLightPathMeters, 2.0e4);
    const float3 twoWayTransmittance = exp(-popeFryAbsorptionPerMeter * totalOpticalPathMeters);

    const float volumeScatterDepthMeters = max(submergedDepthMeters, max(opticalDepthHintMeters, 0.0));
    const float depthTransition = 1.0 - exp(-volumeScatterDepthMeters / 35.0);
    const float3 volumeScatterAlbedoRgb =
        lerp(shallowShelfVolumeScatterAlbedoRgb, deepOceanVolumeScatterAlbedoRgb, depthTransition);
    const float3 volumeScatterRadianceRgb = volumeScatterAlbedoRgb * transmittedSubsurfaceIrradianceRgb;

    WaterRefractionResult result;
    result.underwaterWaterLeavingRadianceRgb =
        twoWayTransmittance * seabedLinearRadianceRgb +
        (float3(1.0, 1.0, 1.0) - twoWayTransmittance) * volumeScatterRadianceRgb;
    result.unrefractedSeabedLinearRadianceRgb = unrefractedSeabedLinearRadianceRgb;
    return result;
}
