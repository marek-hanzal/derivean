// Shared fragment-stage solar eclipse, combined CSM + clipmap horizon + cloud shadow visibility, direct lunar
// irradiance, and atmospheric aerial perspective + HDR/AgX display resolve for PlanetSurface and VolumetricTerrain.
#pragma once

#include "planet-surface/AtmosphereLookupUniforms.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceCascadeShadowSampling.slang"
#include "planet-surface/SurfaceCloudAerialPerspective.slang"
#include "planet-surface/SurfaceEmissionRadiance.slang"
#include "planet-surface/SurfaceLightingClipmap.slang"
#include "planet-surface/SurfaceShadingEpilogue.slang"
#include "world/CloudShadows.slang"

struct SurfaceSolarEclipseContext {
    float3 sunDirectionUnit;
    float horizonFraction;
    float solarEclipseVisibility;
};

SurfaceSolarEclipseContext evaluateSurfaceSolarEclipseContext(
    PlanetSurfaceUniforms uniforms, float3 planetCenteredPosition, float3 radialUpUnit
) {
    SurfaceSolarEclipseContext context;
    const bool hasSolarDisc = uniforms.localEclipseGeometry.sunCenterAndRadius.w > 0.0;
    const float3 toSun = uniforms.localEclipseGeometry.sunCenterAndRadius.xyz - planetCenteredPosition;
    context.sunDirectionUnit = hasSolarDisc ? normalize(toSun) : uniforms.localSunAndCellsPerSide.xyz;
    context.horizonFraction = hasSolarDisc
        ? evaluateSolarDiscHorizonFraction(toSun, uniforms.localEclipseGeometry.sunCenterAndRadius.w, radialUpUnit)
        : (dot(radialUpUnit, context.sunDirectionUnit) > 0.0 ? 1.0 : 0.0);
    context.solarEclipseVisibility = (context.horizonFraction > 0.0 && uniforms.regionalGeometry.y != 0u)
        ? evaluatePlanetSolarVisibility(planetCenteredPosition, radialUpUnit, uniforms.localEclipseGeometry)
        : 1.0;
    return context;
}

float evaluateSurfaceDirectionalShadowVisibility(
    Sampler2DArray cascadeShadowDepthArray, CascadeShadowShaderUniforms cascadeShadowUniforms,
    PlanetSurfaceUniforms uniforms, float2 chartPositionMeters, float shadowOriginElevationMeters,
    float surfaceElevationMeters, float3 radialUpUnit, float3 surfaceOffsetFromEyeMeters, float3 shadingNormalUnit,
    float3 lightDirectionUnit, float2 pixelPosition, float planetRadiusMeters, float lightAngularRadiusRadians,
    float clipmapOuterFadeWeight, int baseClipmapRingIndex, float horizonShadowStartDistanceMeters,
    float casterIdentifier, float atmospherePressureScale
) {
    // Inside active 4-cascade coverage (0..3.2 km), start the coarse clipmap horizon march beyond the cascade shadow
    // volume so 64 m clipmap texels never fight crisp depth-map shadows, then glide smoothly down to native ring
    // spacing over 3.2..3.8 km BEFORE Cascade 3 begins fading across 3.8..4.8 km (zero bright seam band).
    float resolvedHorizonStartDistanceMeters = horizonShadowStartDistanceMeters;
    const bool cascadesMatchCaster =
        cascadeShadowUniforms.activeAndBlendParameters.x > 0.5 &&
        abs(cascadeShadowUniforms.activeAndBlendParameters.y - casterIdentifier) <= 0.25;
    if (cascadesMatchCaster) {
        const float viewDepthMeters =
            dot(surfaceOffsetFromEyeMeters, cascadeShadowUniforms.cameraForwardAndInverseResolution.xyz);
        const float horizonBlendStartMeters = cascadeShadowUniforms.activeAndBlendParameters.z;
        const float cascadeInteriorHorizonStartMeters =
            max(horizonShadowStartDistanceMeters, max(horizonBlendStartMeters - 600.0, 24.0));
        const float horizonRampStartMeters = max(horizonBlendStartMeters - 600.0, 0.0);
        const float horizonHandoffWeight =
            smoothstep(horizonRampStartMeters, horizonBlendStartMeters, viewDepthMeters);
        resolvedHorizonStartDistanceMeters = lerp(cascadeInteriorHorizonStartMeters, 0.0, horizonHandoffWeight);
    }

    // Evaluate 4-cascade directional depth shadows FIRST so shadowed fragments inside 4.8 km immediately skip both
    // the 18-step clipmap horizon raymarch and cloud shadow evaluation.
    float terrainShadow = evaluateCascadeShadowVisibility(
        cascadeShadowDepthArray, cascadeShadowUniforms, casterIdentifier, surfaceOffsetFromEyeMeters,
        shadingNormalUnit, lightDirectionUnit, pixelPosition);
    if (terrainShadow <= 1.0e-4) {
        return 0.0;
    }
    terrainShadow = min(terrainShadow, evaluateSurfaceHorizonShadow(
        uniforms.surfaceClipmap, chartPositionMeters, shadowOriginElevationMeters, radialUpUnit, lightDirectionUnit,
        planetRadiusMeters, lightAngularRadiusRadians, clipmapOuterFadeWeight, baseClipmapRingIndex, 12,
        resolvedHorizonStartDistanceMeters, uniforms.maximumPlanetaryReliefMeters));
    if (terrainShadow > 1.0e-4 && atmospherePressureScale > 0.0) {
        terrainShadow *= evaluateSurfaceChartCloudShadow(
            radialUpUnit, lightDirectionUnit, uniforms.chartEastWorldAndReserved.xyz,
            uniforms.chartUpWorldAndReserved.xyz, uniforms.chartSouthWorldAndReserved.xyz, planetRadiusMeters,
            surfaceElevationMeters, uniforms.atmosphericOptics);
    }
    return terrainShadow;
}

float3 evaluateSurfaceDirectMoonLighting(
    Sampler2D atmosphereDirectTransmittanceTexture, AtmosphereLookupSamplingUniforms atmosphereLookupUniforms,
    Sampler2DArray cascadeShadowDepthArray, CascadeShadowShaderUniforms cascadeShadowUniforms,
    PlanetSurfaceUniforms uniforms, float3 surfacePointMeters, float2 chartPositionMeters,
    float shadowOriginElevationMeters, float surfaceElevationMeters, float3 radialUpUnit,
    float3 surfaceOffsetFromEyeMeters, float3 shadingNormalUnit, float2 pixelPosition, float planetRadiusMeters,
    float clipmapOuterFadeWeight, int baseClipmapRingIndex, float horizonShadowStartDistanceMeters,
    float atmospherePressureScale, float roofOcclusionFactor, float waterWeight, float sunlight,
    float3 directLunarLightTint, out float3 moonDirectionUnitOut, out float3 directMoonTransmittanceOut
) {
    moonDirectionUnitOut = float3(0.0, 1.0, 0.0);
    directMoonTransmittanceOut = float3(-1.0, -1.0, -1.0);
    const float lunarIrradianceScale = uniforms.localMoonDirectionAndIrradianceScale.w;
    const float moonDirectionLength = length(uniforms.localMoonDirectionAndIrradianceScale.xyz);
    if (lunarIrradianceScale <= 1.0e-5 || moonDirectionLength <= 1.0e-5) {
        return float3(0.0, 0.0, 0.0);
    }
    moonDirectionUnitOut = uniforms.localMoonDirectionAndIrradianceScale.xyz / moonDirectionLength;
    float directMoonVisibility =
        smoothstep(-0.02, 0.04, dot(radialUpUnit, moonDirectionUnitOut)) * roofOcclusionFactor;
    if (directMoonVisibility > 0.0 && (dot(shadingNormalUnit, moonDirectionUnitOut) > -0.06 || waterWeight > 0.0) &&
        sunlight < 0.05) {
        directMoonVisibility *= evaluateSurfaceDirectionalShadowVisibility(
            cascadeShadowDepthArray, cascadeShadowUniforms, uniforms, chartPositionMeters, shadowOriginElevationMeters,
            surfaceElevationMeters, radialUpUnit, surfaceOffsetFromEyeMeters, shadingNormalUnit, moonDirectionUnitOut,
            pixelPosition, planetRadiusMeters, 0.0085, clipmapOuterFadeWeight, baseClipmapRingIndex,
            horizonShadowStartDistanceMeters, 2.0, atmospherePressureScale);
    }
    const float3 directMoonIrradianceOverPi = evaluateSurfaceDirectMoonIrradianceOverPiWithLookup(
        atmosphereDirectTransmittanceTexture, atmosphereLookupUniforms, surfacePointMeters, moonDirectionUnitOut,
        planetRadiusMeters, uniforms.solarIrradianceAndLightingOptions.w, atmospherePressureScale,
        uniforms.atmosphericOptics, directLunarLightTint, directMoonVisibility, lunarIrradianceScale,
        directMoonTransmittanceOut);
    if (directMoonVisibility <= 0.0) {
        directMoonTransmittanceOut = float3(-1.0, -1.0, -1.0);
    }
    return directMoonIrradianceOverPi;
}

float4 finalizeSurfaceFragmentDisplayOutput(
    Sampler3D volumetricCloudShapeTexture, Sampler3D volumetricCloudDetailTexture,
    Sampler3D aerialPerspectiveInscatterTexture, Sampler3D aerialPerspectiveOpticalDepthTexture,
    AtmosphereLookupSamplingUniforms atmosphereLookupUniforms, PlanetSurfaceUniforms uniforms,
    float3 reflectedRadiance, float emissionTemperatureKelvin, float3 surfacePointMeters,
    float3 surfaceOffsetFromEyeMeters, float2 pixelPosition, float planetRadiusMeters, float atmospherePressureScale
) {
    const float3 emissionRadiance =
        resolveSurfaceEmissionRadiance(emissionTemperatureKelvin, uniforms.ambientMoltenSkinParameters);
    const float3 surfaceRadiance = applySurfaceAtmosphericAndCloudAerialPerspectiveWithLookup(
        volumetricCloudShapeTexture, volumetricCloudDetailTexture, aerialPerspectiveInscatterTexture,
        aerialPerspectiveOpticalDepthTexture, atmosphereLookupUniforms, reflectedRadiance + emissionRadiance,
        surfacePointMeters, surfaceOffsetFromEyeMeters, uniforms.localObserverAndSolarRadiusRadians.xyz,
        uniforms.localSunAndCellsPerSide.xyz, uniforms.solarIrradianceAndLightingOptions.x,
        uniforms.localMoonDirectionAndIrradianceScale.xyz, uniforms.localMoonDirectionAndIrradianceScale.w,
        planetRadiusMeters, uniforms.solarIrradianceAndLightingOptions.w, atmospherePressureScale,
        uniforms.localObserverAndSolarRadiusRadians.w, uniforms.atmosphericOptics, uniforms.localEclipseGeometry,
        uniforms.regionalGeometry.y != 0u, uniforms.chartEastWorldAndReserved.xyz, uniforms.chartUpWorldAndReserved.xyz,
        uniforms.chartSouthWorldAndReserved.xyz, pixelPosition, uniforms.cascadeAnchorSurfacePointAndReserved.w,
        uniforms.surfaceWeatheringAndValleyHazeParameters, uniforms.flashlightConeAndReferenceDistance.w);
    return resolveSurfaceDisplayOutput(surfaceRadiance, 1.0, uniforms.cameraExposureScale, uniforms.linearHdrOutput > 0.5);
}
