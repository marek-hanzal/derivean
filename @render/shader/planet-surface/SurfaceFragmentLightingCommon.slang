// Shared fragment-stage solar eclipse, clipmap horizon + cloud shadow visibility, direct lunar irradiance, and
// atmospheric aerial perspective + HDR/AgX display resolve for PlanetSurface and deferred surface shading.
#pragma once

#include "planet-surface/AtmosphereLookupUniforms.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceCloudAerialPerspective.slang"
#include "planet-surface/SurfaceEmissionRadiance.slang"
#include "planet-surface/SurfaceLightingClipmap.slang"
#include "planet-surface/SurfaceShadingEpilogue.slang"
#include "world/CloudShadows.slang"
#include "world/OctahedralNormalEncoding.slang"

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
    PlanetSurfaceUniforms uniforms, float2 chartPositionMeters, float shadowOriginElevationMeters,
    float surfaceElevationMeters, float3 radialUpUnit, float3 lightDirectionUnit, float planetRadiusMeters,
    float lightAngularRadiusRadians, float clipmapOuterFadeWeight, int baseClipmapRingIndex,
    float atmospherePressureScale, float minimumHorizonStartDistanceMeters = 0.0,
    float beerShadowTransmittance = 1.0, float beerShadowCoverageWeight = 0.0
) {
    float terrainShadow = evaluateSurfaceHorizonShadow(
        uniforms.surfaceClipmap, chartPositionMeters, shadowOriginElevationMeters, radialUpUnit, lightDirectionUnit,
        planetRadiusMeters, lightAngularRadiusRadians, clipmapOuterFadeWeight, baseClipmapRingIndex, 18,
        minimumHorizonStartDistanceMeters, uniforms.maximumPlanetaryReliefMeters);
    if (terrainShadow > 1.0e-4 && atmospherePressureScale > 0.0) {
        const float clampedBeerWeight = saturate(beerShadowCoverageWeight);
        const float analyticCloudShadow = (clampedBeerWeight < 0.999)
            ? evaluateSurfaceChartCloudShadow(
                  radialUpUnit, lightDirectionUnit, uniforms.chartEastWorldAndReserved.xyz,
                  uniforms.chartUpWorldAndReserved.xyz, uniforms.chartSouthWorldAndReserved.xyz, planetRadiusMeters,
                  surfaceElevationMeters, uniforms.atmosphericOptics)
            : 1.0;
        terrainShadow *= lerp(analyticCloudShadow, saturate(beerShadowTransmittance), clampedBeerWeight);
    }
    return terrainShadow;
}

float3 evaluateSurfaceDirectMoonLighting(
    Sampler2D<half4> atmosphereDirectTransmittanceTexture, AtmosphereLookupSamplingUniforms atmosphereLookupUniforms,
    PlanetSurfaceUniforms uniforms, float3 surfacePointMeters, float2 chartPositionMeters,
    float shadowOriginElevationMeters, float surfaceElevationMeters, float3 radialUpUnit, float3 shadingNormalUnit,
    float planetRadiusMeters, float clipmapOuterFadeWeight, int baseClipmapRingIndex, float atmospherePressureScale,
    float roofOcclusionFactor, float waterWeight, float sunlight, float3 directLunarLightTint,
    out float3 moonDirectionUnitOut, out float3 directMoonTransmittanceOut,
    float minimumHorizonStartDistanceMeters = 0.0, float virtualShadowVisibilityMultiplier = 1.0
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
        const float horizonMoonShadow = evaluateSurfaceDirectionalShadowVisibility(
            uniforms, chartPositionMeters, shadowOriginElevationMeters, surfaceElevationMeters, radialUpUnit,
            moonDirectionUnitOut, planetRadiusMeters, 0.0085, clipmapOuterFadeWeight, baseClipmapRingIndex,
            atmospherePressureScale, minimumHorizonStartDistanceMeters);
        directMoonVisibility *= min(horizonMoonShadow, virtualShadowVisibilityMultiplier);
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

// Eddington (1916) / Meador & Weaver (1980) overcast sky-dome transition shared identically by deferred terrain
// shading and translucent fluid lighting: transitions clear-sky dome ambient smoothly toward soft overcast diffuse
// light modulated by planetary Rayleigh chromaticity on thin-to-moderate atmospheres while leaving optically thick
// multi-scattering atmospheres untouched.
float3 applySurfaceOvercastSkyDomeTransition(
    float3 atmosphericSkyDomeBoostRgb, PlanetSurfaceUniforms uniforms, float atmospherePressureScale,
    float solarZenithCosine, float beerShadowCoverageWeight, float beerShadowEddingtonTransmission,
    float surfaceHemisphereFactor, float skyDomeOcclusionFactor, float solarEclipseVisibility
) {
    if (atmospherePressureScale <= 0.0) {
        return atmosphericSkyDomeBoostRgb;
    }
    const float cloudCoverage = saturate(uniforms.atmosphericOptics.cloudDeckAltitudeCoverageAndExtinction.z);
    const float cloudExtinctionGate =
        smoothstep(0.0005, 0.0022, uniforms.atmosphericOptics.cloudDeckAltitudeCoverageAndExtinction.w);
    const float multiScatterWeight = saturate(uniforms.atmosphericOptics.mieOpticalDepthAndMultiScatterWeight.w);
    const float thinAtmosphereGate = 1.0 - smoothstep(0.35, 0.78, multiScatterWeight);
    const float overcastBlend = smoothstep(0.35, 0.96, cloudCoverage) * cloudExtinctionGate * thinAtmosphereGate;
    if (overcastBlend <= 1.0e-4) {
        return atmosphericSkyDomeBoostRgb;
    }
    const float eddingtonTransmission = (beerShadowCoverageWeight > 0.5)
        ? beerShadowEddingtonTransmission
        : evaluateCloudOvercastDiffuseTransmission(uniforms.atmosphericOptics, solarZenithCosine);
    const float3 planetaryMultiScatterTint =
        max(uniforms.atmosphericOptics.multiScatterTintAndSurfaceSunTransmittance.xyz, float3(0.05, 0.05, 0.05));
    const float tintPeak = max(planetaryMultiScatterTint.x,
                               max(planetaryMultiScatterTint.y, planetaryMultiScatterTint.z));
    const float3 normalizedPlanetaryTint = planetaryMultiScatterTint / max(tintPeak, 1.0e-4);
    const float3 neutralOvercastTint =
        lerp(float3(0.86, 0.91, 0.98), float3(1.00, 0.86, 0.72), 1.0 - smoothstep(-0.02, 0.25, solarZenithCosine));
    const float3 overcastTint = uniforms.atmosphericOptics.cloudAlbedoAndPhaseAsymmetry.xyz *
        lerp(neutralOvercastTint, normalizedPlanetaryTint, smoothstep(0.12, 0.55, multiScatterWeight));
    const float overcastDiffuseIrradiance = referenceSolarIrradianceOverPi *
        uniforms.solarIrradianceAndLightingOptions.x * max(solarZenithCosine, 0.0) * eddingtonTransmission *
        surfaceHemisphereFactor * skyDomeOcclusionFactor * solarEclipseVisibility;
    const float3 overcastSkyDomeBoost =
        overcastTint * overcastDiffuseIrradiance +
        evaluateThermalSkyDomeAmbient(uniforms.atmosphericOptics) * skyDomeOcclusionFactor;
    return lerp(atmosphericSkyDomeBoostRgb, overcastSkyDomeBoost, overcastBlend);
}

float4 finalizeSurfaceFragmentDisplayOutput(
    Sampler3D<half4> volumetricCloudShapeTexture, Sampler3D<half4> volumetricCloudDetailTexture,
    Sampler3D<half4> aerialPerspectiveInscatterTexture, Sampler3D<half4> aerialPerspectiveOpticalDepthTexture,
    AtmosphereLookupSamplingUniforms atmosphereLookupUniforms, PlanetSurfaceUniforms uniforms,
    float3 reflectedRadiance, float emissionTemperatureKelvin, float3 surfacePointMeters,
    float3 surfaceOffsetFromEyeMeters, float2 pixelPosition, float planetRadiusMeters, float atmospherePressureScale,
    float3 terrainBounceRadianceRgb = float3(0.0, 0.0, 0.0)
) {
    const float3 emissionRadiance =
        resolveSurfaceEmissionRadiance(emissionTemperatureKelvin, uniforms.ambientMoltenSkinParameters);
    const half3 combinedSurfaceHalf = min(
        clampLinearRadianceToSafeHalf3(reflectedRadiance) + clampLinearRadianceToSafeHalf3(emissionRadiance),
        half3(half(maximumSafeHalfFloatRadiance), half(maximumSafeHalfFloatRadiance), half(maximumSafeHalfFloatRadiance)));
    const float3 surfaceRadiance = applySurfaceAtmosphericAndCloudAerialPerspectiveWithLookup(
        volumetricCloudShapeTexture, volumetricCloudDetailTexture, aerialPerspectiveInscatterTexture,
        aerialPerspectiveOpticalDepthTexture, atmosphereLookupUniforms, float3(combinedSurfaceHalf),
        surfacePointMeters, surfaceOffsetFromEyeMeters, uniforms.localObserverAndSolarRadiusRadians.xyz,
        uniforms.localSunAndCellsPerSide.xyz, uniforms.solarIrradianceAndLightingOptions.x,
        uniforms.localMoonDirectionAndIrradianceScale.xyz, uniforms.localMoonDirectionAndIrradianceScale.w,
        planetRadiusMeters, uniforms.solarIrradianceAndLightingOptions.w, atmospherePressureScale,
        uniforms.localObserverAndSolarRadiusRadians.w, uniforms.atmosphericOptics, uniforms.localEclipseGeometry,
        uniforms.regionalGeometry.y != 0u, uniforms.chartEastWorldAndReserved.xyz, uniforms.chartUpWorldAndReserved.xyz,
        uniforms.chartSouthWorldAndReserved.xyz, pixelPosition, uniforms.cascadeAnchorSurfacePointAndReserved.w,
        uniforms.surfaceWeatheringAndValleyHazeParameters, uniforms.flashlightConeAndReferenceDistance.w,
        terrainBounceRadianceRgb, (uniforms.regionalGeometry.x & 16u) != 0u,
        uniforms.solarIrradianceAndLightingOptions.y);
    return resolveSurfaceDisplayOutput(
        surfaceRadiance, 1.0, uniforms.cameraExposureScale, uniforms.linearHdrOutput > 0.5, pixelPosition);
}
