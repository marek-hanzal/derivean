// Shared dielectric lighting, atmospheric transmittance/sky dome evaluation, and Hillaire (2020) aerial perspective
// resolve used by Band B breakline-aligned meshlets and Band C curved horizon rings.
#pragma once

#include "planet-surface/SurfaceDielectricShading.slang"
#include "planet-surface/SurfaceFlashlight.slang"
#include "planet-surface/SurfaceFragmentLightingCommon.slang"

float4 evaluateThreeBandShadedSurfaceOutput(
    Sampler3D volumetricCloudShapeTexture, Sampler3D volumetricCloudDetailTexture,
    Sampler3D aerialPerspectiveInscatterTexture, Sampler3D aerialPerspectiveOpticalDepthTexture,
    Sampler2D atmosphereDirectTransmittanceTexture, AtmosphereLookupSamplingUniforms atmosphereLookupUniforms,
    PlanetSurfaceUniforms uniforms, float3 linearAlbedo, float3 shadingNormal, float3 geometricNormal,
    float3 radialUp, float3 surfacePointMeters, float3 surfaceOffsetFromEyeMeters, float2 chartPositionMeters,
    float2 pixelPosition, float planetRadiusMeters, float4 resolvedOpticalChannels, float surfaceTemperatureKelvin,
    float directSolarVisibility, float horizonFraction, float solarEclipseVisibility, float3 sunDirection,
    float3 moonDirectionUnit, float3 directMoonIrradianceOverPi, float indirectOcclusion,
    float clipmapOuterFadeWeight, int baseClipmapRingIndex) {
    const float eyeDistanceMeters = length(surfaceOffsetFromEyeMeters);
    const float3 viewDirectionUnit = -surfaceOffsetFromEyeMeters / max(eyeDistanceMeters, 1.0e-5);
    const float atmospherePressureScale = uniforms.solarIrradianceAndLightingOptions.z;

    float terrainSkyVisibility = 1.0;
    float3 unifiedBounceIrradiance = float3(0.0, 0.0, 0.0);
    if (clipmapOuterFadeWeight > 0.0) {
        samplePreintegratedTerrainOcclusionAndBounce(
            uniforms.surfaceClipmap, chartPositionMeters, radialUp, shadingNormal, clipmapOuterFadeWeight,
            baseClipmapRingIndex, terrainSkyVisibility, unifiedBounceIrradiance);
    }

    const float upwardHemisphereWeight = 0.5 + 0.5 * dot(shadingNormal, radialUp);
    const float skyExposureFactor = lerp(0.18, 1.0, terrainSkyVisibility);
    const float solarElevationWeight = smoothstep(-0.14, 0.22, dot(radialUp, sunDirection)) * solarEclipseVisibility;
    const float atmosphereBlendWeight = smoothstep(0.0, 0.25, atmospherePressureScale);
    const float ambientFloorRadiance = (0.020 + 0.016 * upwardHemisphereWeight) * skyExposureFactor *
        lerp(1.0, 0.22, atmosphereBlendWeight * solarElevationWeight);
    const float airlessSkyContribution =
        0.020 * (1.0 - atmosphereBlendWeight) * horizonFraction * uniforms.solarIrradianceAndLightingOptions.x *
        skyExposureFactor;
    const float squaredSkyVisibility = terrainSkyVisibility * terrainSkyVisibility;

    float3 directSunTransmittance = float3(1.0, 1.0, 1.0);
    float3 skyDomeIrradiance = float3(0.0, 0.0, 0.0);
    evaluateSurfaceAtmosphericDirectAndSkyIrradianceWithLookup(
        atmosphereDirectTransmittanceTexture, atmosphereLookupUniforms, surfacePointMeters, shadingNormal,
        sunDirection, planetRadiusMeters, uniforms.solarIrradianceAndLightingOptions.w, atmospherePressureScale,
        uniforms.localObserverAndSolarRadiusRadians.w, uniforms.solarIrradianceAndLightingOptions.x,
        solarElevationWeight, squaredSkyVisibility, skyExposureFactor, uniforms.atmosphericOptics,
        directSunTransmittance, skyDomeIrradiance);

    const float3 totalDiffuseSkyAndBounce =
        float3(ambientFloorRadiance + airlessSkyContribution) + skyDomeIrradiance + unifiedBounceIrradiance;
    const float3 directSolarIrradianceOverPi = directSunTransmittance *
        (referenceSolarIrradianceOverPi * directSolarVisibility * uniforms.solarIrradianceAndLightingOptions.x);
    const SurfaceFlashlightLightSample flashlightSample = evaluateSurfaceFlashlightLightSample(
        surfaceOffsetFromEyeMeters, uniforms.flashlightOriginOffsetAndRangeMeters,
        uniforms.flashlightDirectionAndPower, uniforms.flashlightConeAndReferenceDistance);

    const float3 reflectedRadiance = evaluateDielectricSolidSurfaceRadiance(
        linearAlbedo, shadingNormal, geometricNormal, viewDirectionUnit, resolvedOpticalChannels, 0.0, 0.0,
        totalDiffuseSkyAndBounce, sunDirection, directSolarIrradianceOverPi, moonDirectionUnit,
        directMoonIrradianceOverPi, flashlightSample, 1.0, indirectOcclusion, 1.0, true, 0.0);

    return finalizeSurfaceFragmentDisplayOutput(
        volumetricCloudShapeTexture, volumetricCloudDetailTexture, aerialPerspectiveInscatterTexture,
        aerialPerspectiveOpticalDepthTexture, atmosphereLookupUniforms, uniforms, reflectedRadiance,
        surfaceTemperatureKelvin, surfacePointMeters, surfaceOffsetFromEyeMeters, pixelPosition, planetRadiusMeters,
        atmospherePressureScale);
}
