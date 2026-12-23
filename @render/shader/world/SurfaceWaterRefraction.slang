// Depth-safe 3D Snell refraction, zero-double-fog pre-aerial-perspective seabed radiance recovery,
// two-way Pope & Fry (1997) Beer-Lambert spectral absorption, and Morel & Prieur (1977) / Gordon et al. (1988)
// water-column volume backscatter for Pass 2 translucent physical 3D liquid water.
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

// Reconstructs exact linear Euclidean ray distance from the reversed-Z D32_FLOAT opaque depth copy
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

float3 recoverPreAerialPerspectiveSeabedRadianceRgb(
    float3 sampledOpaqueRgb, float3 airTransmittance, float3 airInscatter, float requestedExposure,
    bool useLinearHdrPipeline
) {
    const float cameraExposure = requestedExposure > 0.0 ? requestedExposure : 0.94;
    if (useLinearHdrPipeline) {
        const float3 opaqueCopyRadiance = max(sampledOpaqueRgb, float3(0.0, 0.0, 0.0)) / cameraExposure;
        const float3 recoveredRadiance =
            (opaqueCopyRadiance - airInscatter) / max(airTransmittance, float3(0.02, 0.02, 0.02));
        return clamp(recoveredRadiance, float3(0.0, 0.0, 0.0), float3(65000.0, 65000.0, 65000.0));
    }
    const float3 approximateDisplayLinear = pow(saturate(sampledOpaqueRgb), float3(2.2, 2.2, 2.2));
    return approximateDisplayLinear / cameraExposure;
}

WaterRefractionResult evaluateWaterRefractionAndVolumeRadiance(
    Sampler2D opaqueSceneColorTexture,
    Sampler2D opaqueDepthTexture,
    float4x4 viewProjection,
    float4 viewportOriginAndInverseDepthSize,
    uint2 viewportSizePixels,
    float4 projectionNearFarAndOutputFlags,
    float3 cameraLookChartUnit,
    float2 clipPositionPixels,
    float3 surfaceOffsetFromEyeMeters,
    float3 waterNormalUnit,
    float3 radialUpUnit,
    float3 viewDirectionUnit,
    float opticalDepthHintMeters,
    float3 airTransmittance,
    float3 airInscatter,
    float requestedExposure,
    float3 transmittedSubsurfaceIrradianceRgb,
    float effectiveRefractedLightCosine,
    float flashlightDominanceWeight
) {
    const float3 refractedRayRaw = refract(-viewDirectionUnit, waterNormalUnit, airToWaterRefractiveIndexRatio);
    const float3 refractedRayUnit =
        dot(refractedRayRaw, refractedRayRaw) > 1.0e-6 ? normalize(refractedRayRaw) : -viewDirectionUnit;
    const bool useLinearHdrPipeline = projectionNearFarAndOutputFlags.z > 0.5;
    const bool hasOpaqueSceneCopies = projectionNearFarAndOutputFlags.w > 0.5;

    float underwaterViewPathMeters = 0.0;
    float3 seabedLinearRadianceRgb = float3(0.0, 0.0, 0.0);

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
        const float2 halfTexelMargin = 0.5 * inverseDepthSize;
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
        const float rawUnderwaterViewPathMeters = max(rawOpaqueRayDistanceMeters - waterRayDistanceMeters, 0.0);

        const float3 refractedOffsetFromEyeMeters =
            surfaceOffsetFromEyeMeters + refractedRayUnit * min(rawUnderwaterViewPathMeters, maximumRefractionProbeMeters);
        const float4 refractedClip = mul(viewProjection, float4(refractedOffsetFromEyeMeters, 1.0));
        const float2 refractedNormalizedDevice = refractedClip.xy / max(abs(refractedClip.w), 1.0e-5);
        const float2 refractedViewportFraction = float2(
            0.5 + 0.5 * refractedNormalizedDevice.x,
            0.5 - 0.5 * refractedNormalizedDevice.y
        );
        const float2 refractedScreenCoordinate = clamp(
            viewportMinimumCoordinate + refractedViewportFraction * viewportExtentCoordinate,
            clampedMinimumCoordinate,
            clampedMaximumCoordinate
        );
        const float refractedOffsetLengthMeters = max(length(refractedOffsetFromEyeMeters), 1.0e-4);
        const float refractedRayLookCosine =
            max(dot(refractedOffsetFromEyeMeters / refractedOffsetLengthMeters, cameraLookChartUnit), 1.0e-4);
        const float refractedOpaqueRayDistanceMeters = reconstructOpaqueSceneRayDistanceMeters(
            opaqueDepthTexture, refractedScreenCoordinate, nearPlaneMeters, farPlaneMeters, refractedRayLookCosine
        );

        const bool rawSampleHitSolid = rawOpaqueRayDistanceMeters < farPlaneMeters * 0.98;
        const bool refractedSampleHitSky = refractedOpaqueRayDistanceMeters >= farPlaneMeters * 0.98;
        const bool refractedDepthSafe =
            (refractedClip.w > 0.0) &&
            (refractedOpaqueRayDistanceMeters > waterRayDistanceMeters + minimumRefractedDepthMarginMeters) &&
            !(rawSampleHitSolid && refractedSampleHitSky);

        const float2 selectedSampleCoordinate = refractedDepthSafe ? refractedScreenCoordinate : screenCoordinate;
        underwaterViewPathMeters = refractedDepthSafe
            ? (refractedOpaqueRayDistanceMeters - waterRayDistanceMeters)
            : rawUnderwaterViewPathMeters;

        const float3 sampledOpaqueRgb = opaqueSceneColorTexture.SampleLevel(selectedSampleCoordinate, 0.0).rgb;
        seabedLinearRadianceRgb = recoverPreAerialPerspectiveSeabedRadianceRgb(
            sampledOpaqueRgb, airTransmittance, airInscatter, requestedExposure, useLinearHdrPipeline
        );
    } else {
        const float downwardRefractedCosine = max(-dot(refractedRayUnit, radialUpUnit), 0.35);
        underwaterViewPathMeters = max(opticalDepthHintMeters, 0.0) / downwardRefractedCosine;
        seabedLinearRadianceRgb = fallbackSeabedAlbedoRgb * transmittedSubsurfaceIrradianceRgb;
    }

    const float submergedDepthMeters = max(-dot(refractedRayUnit, radialUpUnit) * underwaterViewPathMeters, 0.0);
    const float celestialDownwardPathMeters = submergedDepthMeters / max(effectiveRefractedLightCosine, 0.66);
    const float downwardLightPathMeters =
        lerp(celestialDownwardPathMeters, underwaterViewPathMeters, saturate(flashlightDominanceWeight));
    const float totalOpticalPathMeters = min(underwaterViewPathMeters + downwardLightPathMeters, 2.0e4);
    const float3 twoWayTransmittance = exp(-popeFryAbsorptionPerMeter * totalOpticalPathMeters);

    const float depthTransition = 1.0 - exp(-submergedDepthMeters / 35.0);
    const float3 volumeScatterAlbedoRgb =
        lerp(shallowShelfVolumeScatterAlbedoRgb, deepOceanVolumeScatterAlbedoRgb, depthTransition);
    const float3 volumeScatterRadianceRgb = volumeScatterAlbedoRgb * transmittedSubsurfaceIrradianceRgb;

    WaterRefractionResult result;
    result.underwaterWaterLeavingRadianceRgb =
        twoWayTransmittance * seabedLinearRadianceRgb +
        (float3(1.0, 1.0, 1.0) - twoWayTransmittance) * volumeScatterRadianceRgb;
    result.unrefractedSeabedLinearRadianceRgb = seabedLinearRadianceRgb;
    return result;
}
