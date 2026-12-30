// Shared deferred surface lighting setup: evaluates solar eclipse visibility, 4-cascade + 18-step clipmap + Band A
// 3D SDF cone soft shadows, direct lunar irradiance, preintegrated clipmap sky/bounce GI, atmospheric transmittance +
// sky-dome irradiance, flashlight illumination, and GTAO + 3D SDF cone crevice ambient occlusion.
#pragma once

#include "planet-surface/SurfaceFragmentLightingCommon.slang"
#include "sparse-sdf/SparseSdfConeTracing.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"

struct DeferredSurfaceLightingContext {
    float3 sunDirectionUnit;
    float3 directSolarIrradianceOverPi;
    float3 moonDirectionUnit;
    float3 directMoonIrradianceOverPi;
    float3 diffuseSkyAndBounceIrradiance;
    SurfaceFlashlightLightSample flashlightSample;
    float screenSpaceOcclusion;
    float lunarIrradianceScale;
    float atmospherePressureScale;
};

DeferredSurfaceLightingContext evaluateDeferredSurfaceLightingContext(
    PlanetSurfaceUniforms uniforms, AtmosphereLookupSamplingUniforms atmosphereLookupUniforms,
    CascadeShadowShaderUniforms cascadeShadowUniforms, SparseSdfGridUniforms sparseSdfGrid,
    Sampler2D atmosphereDirectTransmittanceTexture, Sampler2DArray cascadeShadowDepthArray,
    Sampler2D screenSpaceAmbientOcclusionTexture, Sampler3D sparseSdfBrickAtlas,
    Texture3D<uint> sparseSdfIndirectionClipmap, uint channelIdentifier, bool isThreeDimensionalSurfel,
    bool isDynamicVoxel, bool isVegetationTuft, float2 screenPositionPixels, float3 surfacePointMeters,
    float3 surfaceOffsetFromEyeMeters, float surfaceRadiusMeters, float planetRadiusMeters, float3 radialUpUnit,
    float3 planetCenteredPosition, float3 surfaceNormalUnit, float3 materialCoordinatesMeters, float eyeDistanceMeters
) {
    const float2 chartPositionMeters = materialCoordinatesMeters.xz;
    const float surfaceElevationMeters = materialCoordinatesMeters.y;
    const float clipmapOuterFadeWeight =
        isDynamicVoxel ? 0.0 : computeClipmapOuterFadeWeight(uniforms.surfaceClipmap, chartPositionMeters);
    const int baseClipmapRingIndex =
        clipmapOuterFadeWeight > 0.0 ? resolveBaseClipmapRing(uniforms.surfaceClipmap, chartPositionMeters) : 4;
    const float horizonShadowStartDistanceMeters = cascadeShadowUniforms.activeAndBlendParameters.x > 0.5 ? 24.0 : 0.0;
    const float atmospherePressureScale = uniforms.solarIrradianceAndLightingOptions.z;
    const float3 shadowEvaluationNormalUnit = isVegetationTuft ? radialUpUnit : surfaceNormalUnit;

    const SurfaceSolarEclipseContext solarContext =
        evaluateSurfaceSolarEclipseContext(uniforms, planetCenteredPosition, radialUpUnit);
    const float3 sunDirectionUnit = solarContext.sunDirectionUnit;
    const float horizonFraction = solarContext.horizonFraction;
#ifdef DERIVEAN_DEFERRED_FAST_FROXEL_ONLY
    const float solarEclipseVisibility = 1.0;
#else
    const float solarEclipseVisibility = solarContext.solarEclipseVisibility;
#endif
    const float rawSolarFacing = dot(surfaceNormalUnit, sunDirectionUnit);
    const bool sparseSdfConeActive =
        (sparseSdfGrid.clipmapDimensionsAndCounts.w & 1u) != 0u && eyeDistanceMeters < 128.0;
    const float3 localEastTangentUnit = normalize(float3(1.0, 0.0, 0.0) - radialUpUnit * radialUpUnit.x);
    const float3 localSouthTangentUnit = cross(localEastTangentUnit, radialUpUnit);
    const float3 surfaceNormalChartUnit = float3(
        dot(surfaceNormalUnit, localEastTangentUnit), dot(surfaceNormalUnit, radialUpUnit),
        dot(surfaceNormalUnit, localSouthTangentUnit));
    const float3 sunDirectionChartUnit = float3(
        dot(sunDirectionUnit, localEastTangentUnit), dot(sunDirectionUnit, radialUpUnit),
        dot(sunDirectionUnit, localSouthTangentUnit));

    float directSolarVisibility = horizonFraction * solarEclipseVisibility;
    if (directSolarVisibility > 0.0 && (rawSolarFacing > -0.06 || isVegetationTuft)) {
        // For Band A Sparse SDF & 3D Surfel pixels, bias the 2.5D macro cascade shadow query slightly outward along
        // up+sun so coarse heightfield triangles never self-shadow 3D-carved recesses/overhangs/crevasses, while tall
        // distant ridges (>5 m) still cast full 4.8 km macro shadows and 3D SDF cone tracing supplies exact 0..64 m shadows!
        const bool isSparseSdfOrSurfelSurface =
            channelIdentifier == visibilityChannelSparseSignedDistanceField || isThreeDimensionalSurfel;
        const float sdfConeBiasFade = sparseSdfConeActive ? (1.0 - smoothstep(95.0, 128.0, eyeDistanceMeters)) : 0.0;
        const float macroCascadeBiasMeters = isSparseSdfOrSurfelSurface ? (2.5 * sdfConeBiasFade) : 0.0;
        const float3 macroShadowSurfaceOffset =
            surfaceOffsetFromEyeMeters + (radialUpUnit + sunDirectionUnit) * macroCascadeBiasMeters;
        const float macroShadowElevationMeters = surfaceElevationMeters + macroCascadeBiasMeters;
        float directionalShadowVisibility = evaluateSurfaceDirectionalShadowVisibility(
            cascadeShadowDepthArray, cascadeShadowUniforms, uniforms, chartPositionMeters, macroShadowElevationMeters,
            macroShadowElevationMeters, radialUpUnit, macroShadowSurfaceOffset, shadowEvaluationNormalUnit,
            sunDirectionUnit, screenPositionPixels, planetRadiusMeters, uniforms.localObserverAndSolarRadiusRadians.w,
            clipmapOuterFadeWeight, baseClipmapRingIndex, horizonShadowStartDistanceMeters, 1.0,
            atmospherePressureScale);
        if (sparseSdfConeActive && directionalShadowVisibility > 1.0e-3) {
            const float sdfSoftShadowVisibility = evaluateSparseSdfConeSoftShadow(
                sparseSdfGrid, sparseSdfBrickAtlas, sparseSdfIndirectionClipmap, materialCoordinatesMeters,
                surfaceNormalChartUnit, sunDirectionChartUnit, eyeDistanceMeters);
            directionalShadowVisibility = min(directionalShadowVisibility, sdfSoftShadowVisibility);
        }
        directSolarVisibility *= directionalShadowVisibility;
    }
    const float sunlight = directSolarVisibility * saturate(rawSolarFacing);
    const float atmosphericPresence = smoothstep(0.0, 0.25, atmospherePressureScale);
    const float3 directLunarLightTint =
        evaluateSurfaceLunarLightTintRgb(uniforms.cascadeAnchorSurfacePointAndReserved.w, atmospherePressureScale);
    float3 moonDirectionUnit = float3(0.0, 1.0, 0.0);
    const float lunarIrradianceScale = uniforms.localMoonDirectionAndIrradianceScale.w;
    const float surfaceAltitudeMeters = max(0.0, surfaceRadiusMeters - planetRadiusMeters);
#ifdef DERIVEAN_DEFERRED_FAST_FROXEL_ONLY
    float3 directMoonIrradianceOverPi = float3(0.0, 0.0, 0.0);
    const float moonDirectionLength = length(uniforms.localMoonDirectionAndIrradianceScale.xyz);
    if (lunarIrradianceScale > 1.0e-5 && moonDirectionLength > 1.0e-5) {
        moonDirectionUnit = uniforms.localMoonDirectionAndIrradianceScale.xyz / moonDirectionLength;
        float directMoonVisibility = smoothstep(-0.02, 0.04, dot(radialUpUnit, moonDirectionUnit));
        if (directMoonVisibility > 0.0 && dot(surfaceNormalUnit, moonDirectionUnit) > -0.06 && sunlight < 0.05) {
            directMoonVisibility *= evaluateSurfaceDirectionalShadowVisibility(
                cascadeShadowDepthArray, cascadeShadowUniforms, uniforms, chartPositionMeters, surfaceElevationMeters,
                surfaceElevationMeters, radialUpUnit, surfaceOffsetFromEyeMeters, surfaceNormalUnit, moonDirectionUnit,
                screenPositionPixels, planetRadiusMeters, 0.0085, clipmapOuterFadeWeight, baseClipmapRingIndex,
                horizonShadowStartDistanceMeters, 2.0, atmospherePressureScale);
        }
        if (directMoonVisibility > 0.0) {
            const float3 moonTransmittance = atmospherePressureScale > 0.0
                ? sampleAtmosphereDirectTransmittanceLookup(
                      atmosphereDirectTransmittanceTexture, surfaceAltitudeMeters,
                      clamp(dot(radialUpUnit, moonDirectionUnit), -1.0, 1.0), planetRadiusMeters,
                      uniforms.solarIrradianceAndLightingOptions.w)
                : float3(1.0, 1.0, 1.0);
            directMoonIrradianceOverPi =
                directLunarLightTint * moonTransmittance * (directMoonVisibility * lunarIrradianceScale);
        }
    }
#else
    float3 unusedDirectMoonTransmittance = float3(-1.0, -1.0, -1.0);
    const float3 directMoonIrradianceOverPi = evaluateSurfaceDirectMoonLighting(
        atmosphereDirectTransmittanceTexture, atmosphereLookupUniforms, cascadeShadowDepthArray, cascadeShadowUniforms,
        uniforms, surfacePointMeters, chartPositionMeters, surfaceElevationMeters, surfaceElevationMeters, radialUpUnit,
        surfaceOffsetFromEyeMeters, surfaceNormalUnit, screenPositionPixels, planetRadiusMeters,
        clipmapOuterFadeWeight, baseClipmapRingIndex, horizonShadowStartDistanceMeters, atmospherePressureScale, 1.0,
        0.0, sunlight, directLunarLightTint, moonDirectionUnit, unusedDirectMoonTransmittance);
#endif

    float terrainSkyVisibility = 1.0;
    float3 unifiedBounceIrradiance = float3(0.0, 0.0, 0.0);
    if (!isDynamicVoxel && clipmapOuterFadeWeight > 0.0) {
        samplePreintegratedTerrainOcclusionAndBounce(
            uniforms.surfaceClipmap, chartPositionMeters, radialUpUnit, surfaceNormalUnit, clipmapOuterFadeWeight,
            baseClipmapRingIndex, terrainSkyVisibility, unifiedBounceIrradiance);
    }

    const float upwardFacing = 0.5 + 0.5 * dot(surfaceNormalUnit, radialUpUnit);
    const float effectiveAmbientOcclusion = isDynamicVoxel ? 1.0 : lerp(0.18, 1.0, terrainSkyVisibility);
    const float solarZenithCosine = clamp(dot(radialUpUnit, sunDirectionUnit), -1.0, 1.0);
    const float solarElevationFactor = smoothstep(-0.14, 0.22, solarZenithCosine) * solarEclipseVisibility;
    const float baseAmbientIrradiance = (0.020 + 0.016 * upwardFacing) * effectiveAmbientOcclusion *
                                        lerp(1.0, 0.22, atmosphericPresence * solarElevationFactor);
    const float daylightSkyDomeIrradiance =
        0.020 * (1.0 - atmosphericPresence) * horizonFraction * uniforms.solarIrradianceAndLightingOptions.x *
        effectiveAmbientOcclusion;
    const float horizonSkyVisibility = terrainSkyVisibility * terrainSkyVisibility;
    float3 directSunTransmittance = float3(1.0, 1.0, 1.0);
    float3 atmosphericSkyDomeBoost = float3(0.0, 0.0, 0.0);
#ifdef DERIVEAN_DEFERRED_FAST_FROXEL_ONLY
    if (atmospherePressureScale > 0.0) {
        directSunTransmittance = sampleAtmosphereDirectTransmittanceLookup(
            atmosphereDirectTransmittanceTexture, surfaceAltitudeMeters, solarZenithCosine, planetRadiusMeters,
            uniforms.solarIrradianceAndLightingOptions.w);
        const float3 atmosphericSkyDomeTint = evaluateSurfaceAtmosphericSkyDomeTintFromTransmittance(
            surfacePointMeters, surfaceNormalUnit, sunDirectionUnit, planetRadiusMeters,
            uniforms.solarIrradianceAndLightingOptions.w, uniforms.atmosphericOptics, horizonSkyVisibility,
            directSunTransmittance, atmosphereLookupUniforms.normalizedAfterglowAndReserved.xyz);
        atmosphericSkyDomeBoost =
            atmosphericSkyDomeTint * (uniforms.atmosphericOptics.absorptionOpticalDepthAndSkyIrradianceBoost.w *
                                      solarElevationFactor * uniforms.solarIrradianceAndLightingOptions.x *
                                      effectiveAmbientOcclusion) +
            evaluateThermalSkyDomeAmbient(uniforms.atmosphericOptics) * effectiveAmbientOcclusion;
    }
#else
    evaluateSurfaceAtmosphericDirectAndSkyIrradianceWithLookup(
        atmosphereDirectTransmittanceTexture, atmosphereLookupUniforms, surfacePointMeters, surfaceNormalUnit,
        sunDirectionUnit, planetRadiusMeters, uniforms.solarIrradianceAndLightingOptions.w, atmospherePressureScale,
        uniforms.localObserverAndSolarRadiusRadians.w, uniforms.solarIrradianceAndLightingOptions.x,
        solarElevationFactor, horizonSkyVisibility, effectiveAmbientOcclusion, uniforms.atmosphericOptics,
        directSunTransmittance, atmosphericSkyDomeBoost);
#endif

    float screenSpaceOcclusion = sampleScreenSpaceAmbientOcclusion(
        screenSpaceAmbientOcclusionTexture, cascadeShadowUniforms, screenPositionPixels);
    if (sparseSdfConeActive) {
        const float sdfConeOcclusion = evaluateSparseSdfConeAmbientOcclusion(
            sparseSdfGrid, sparseSdfBrickAtlas, sparseSdfIndirectionClipmap, materialCoordinatesMeters,
            surfaceNormalChartUnit, eyeDistanceMeters);
        screenSpaceOcclusion = min(screenSpaceOcclusion, sdfConeOcclusion);
    }

    DeferredSurfaceLightingContext context;
    context.sunDirectionUnit = sunDirectionUnit;
    context.directSolarIrradianceOverPi = directSunTransmittance *
        (referenceSolarIrradianceOverPi * directSolarVisibility * uniforms.solarIrradianceAndLightingOptions.x);
    context.moonDirectionUnit = moonDirectionUnit;
    context.directMoonIrradianceOverPi = directMoonIrradianceOverPi;
    context.diffuseSkyAndBounceIrradiance =
        float3(baseAmbientIrradiance + daylightSkyDomeIrradiance) + atmosphericSkyDomeBoost + unifiedBounceIrradiance;
    context.flashlightSample = evaluateSurfaceFlashlightLightSample(
        surfaceOffsetFromEyeMeters, uniforms.flashlightOriginOffsetAndRangeMeters, uniforms.flashlightDirectionAndPower,
        uniforms.flashlightConeAndReferenceDistance);
    context.screenSpaceOcclusion = screenSpaceOcclusion;
    context.lunarIrradianceScale = lunarIrradianceScale;
    context.atmospherePressureScale = atmospherePressureScale;
    return context;
}
