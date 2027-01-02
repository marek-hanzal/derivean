// Shared deferred surface lighting setup: evaluates solar eclipse visibility, Clipmap Virtual Shadow Maps (0.5 m..50 km)
// blended with 18-step clipmap horizon + Band A 3D SDF cone soft shadows, direct lunar irradiance, preintegrated clipmap
// sky/bounce irradiance, atmospheric transmittance + sky-dome irradiance, flashlight illumination, and crevice AO.
#pragma once

#include "planet-surface/SurfaceFragmentLightingCommon.slang"
#include "virtual-shadow-maps/SampleVirtualShadowMap.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"

struct DeferredSurfaceLightingContext {
    float3 sunDirectionUnit;
    float3 directSolarIrradianceOverPi;
    float3 moonDirectionUnit;
    float3 directMoonIrradianceOverPi;
    float3 diffuseSkyAndBounceIrradiance;
    float3 screenSpaceMicroBounceIrradiance;
    SurfaceFlashlightLightSample flashlightSample;
    float ambientOcclusion;
    float lunarIrradianceScale;
    float atmospherePressureScale;
};

DeferredSurfaceLightingContext evaluateDeferredSurfaceLightingContext(
    PlanetSurfaceUniforms uniforms, AtmosphereLookupSamplingUniforms atmosphereLookupUniforms,
    VirtualShadowMapUniforms virtualShadowMapUniforms, bool sparseSdfBandAActive,
    float precomputedSparseSdfConeShadow, float precomputedSparseSdfConeOcclusion,
    float screenSpaceContactShadow, float3 bentAmbientNormalUnit, float screenSpaceSkyVisibility,
    bool visibilityBitmaskOcclusionActive, float visibilityBitmaskOcclusion, float3 visibilityBitmaskMicroBounceRgb,
    Sampler2D<half4> atmosphereDirectTransmittanceTexture, Sampler2D virtualShadowPhysicalAtlasTexture,
    VirtualShadowPageTableReadBuffer virtualShadowPageTableBuffer, uint channelIdentifier,
    bool isThreeDimensionalSurfel, bool isDynamicVoxel, bool isVegetationTuft, float2 screenPositionPixels,
    float3 anchorPointMeters, float3 surfacePointMeters, float3 surfaceOffsetFromEyeMeters, float surfaceRadiusMeters,
    float planetRadiusMeters, float3 radialUpUnit, float3 planetCenteredPosition, float3 surfaceNormalUnit,
    float3 materialCoordinatesMeters, float eyeDistanceMeters
) {
    const float2 chartPositionMeters = materialCoordinatesMeters.xz;
    const float surfaceElevationMeters = materialCoordinatesMeters.y;
    const float clipmapOuterFadeWeight =
        isDynamicVoxel ? 0.0 : computeClipmapOuterFadeWeight(uniforms.surfaceClipmap, chartPositionMeters);
    const int baseClipmapRingIndex =
        clipmapOuterFadeWeight > 0.0 ? resolveBaseClipmapRing(uniforms.surfaceClipmap, chartPositionMeters) : 4;
    const bool virtualShadowActive = virtualShadowMapUniforms.lightDirectionAndActiveSelector.w > 0.5 &&
                                     virtualShadowMapUniforms.sunElevationFadeAndFadeEndMeters.x > 1.0e-4;
    const float horizonShadowStartDistanceMeters = virtualShadowActive ? 24.0 : 0.0;
    const float3 shadowEvaluationNormalUnit = isVegetationTuft ? radialUpUnit : surfaceNormalUnit;
    const float atmospherePressureScale = uniforms.solarIrradianceAndLightingOptions.z;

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
    const bool sparseSdfConeActive = sparseSdfBandAActive && eyeDistanceMeters < 44.0;

    float directSolarVisibility = horizonFraction * solarEclipseVisibility;
    if (directSolarVisibility > 0.0 && (rawSolarFacing > -0.06 || isVegetationTuft)) {
        const bool isSparseSdfOrSurfelSurface =
            channelIdentifier == visibilityChannelSparseSignedDistanceField || isThreeDimensionalSurfel;
        const float sdfConeBiasFade = sparseSdfConeActive ? (1.0 - smoothstep(28.0, 44.0, eyeDistanceMeters)) : 0.0;
        const float macroShadowBiasMeters = isSparseSdfOrSurfelSurface ? (2.0 * sdfConeBiasFade) : 0.0;
        const float3 macroShadowAnchorPointMeters =
            anchorPointMeters + (radialUpUnit + sunDirectionUnit) * macroShadowBiasMeters;
        const float macroShadowElevationMeters = surfaceElevationMeters + macroShadowBiasMeters;
        float directionalShadowVisibility = evaluateSurfaceDirectionalShadowVisibility(
            uniforms, chartPositionMeters, macroShadowElevationMeters, surfaceElevationMeters, radialUpUnit,
            sunDirectionUnit, planetRadiusMeters, uniforms.localObserverAndSolarRadiusRadians.w,
            clipmapOuterFadeWeight, baseClipmapRingIndex, atmospherePressureScale, horizonShadowStartDistanceMeters);
        if (virtualShadowActive && directionalShadowVisibility > 1.0e-3) {
            const float virtualShadowVisibility = evaluateVirtualShadowMapVisibility(
                virtualShadowPhysicalAtlasTexture, virtualShadowMapUniforms, virtualShadowPageTableBuffer, 1.0,
                macroShadowAnchorPointMeters, shadowEvaluationNormalUnit, sunDirectionUnit, screenPositionPixels,
                eyeDistanceMeters);
            directionalShadowVisibility = min(directionalShadowVisibility, virtualShadowVisibility);
        }
        if (sparseSdfConeActive && directionalShadowVisibility > 1.0e-3 && (rawSolarFacing > 0.0 || isVegetationTuft)) {
            directionalShadowVisibility = min(directionalShadowVisibility, precomputedSparseSdfConeShadow);
        }
        if (rawSolarFacing > 0.0) {
            directionalShadowVisibility = min(directionalShadowVisibility, screenSpaceContactShadow);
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
            float moonShadowVisibility = evaluateSurfaceDirectionalShadowVisibility(
                uniforms, chartPositionMeters, surfaceElevationMeters, surfaceElevationMeters, radialUpUnit,
                moonDirectionUnit, planetRadiusMeters, 0.0085, clipmapOuterFadeWeight, baseClipmapRingIndex,
                atmospherePressureScale, horizonShadowStartDistanceMeters);
            if (virtualShadowActive && moonShadowVisibility > 1.0e-3) {
                const float virtualMoonShadowVisibility = evaluateVirtualShadowMapVisibility(
                    virtualShadowPhysicalAtlasTexture, virtualShadowMapUniforms, virtualShadowPageTableBuffer, 2.0,
                    anchorPointMeters, shadowEvaluationNormalUnit, moonDirectionUnit, screenPositionPixels,
                    eyeDistanceMeters);
                moonShadowVisibility = min(moonShadowVisibility, virtualMoonShadowVisibility);
            }
            directMoonVisibility *= moonShadowVisibility;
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
    float virtualMoonShadowVisibility = 1.0;
    const float rawMoonDirectionLength = length(uniforms.localMoonDirectionAndIrradianceScale.xyz);
    if (virtualShadowActive && lunarIrradianceScale > 1.0e-5 && rawMoonDirectionLength > 1.0e-5 && sunlight < 0.05) {
        const float3 candidateMoonDirectionUnit =
            uniforms.localMoonDirectionAndIrradianceScale.xyz / rawMoonDirectionLength;
        virtualMoonShadowVisibility = evaluateVirtualShadowMapVisibility(
            virtualShadowPhysicalAtlasTexture, virtualShadowMapUniforms, virtualShadowPageTableBuffer, 2.0,
            anchorPointMeters, shadowEvaluationNormalUnit, candidateMoonDirectionUnit, screenPositionPixels,
            eyeDistanceMeters);
    }
    const float3 directMoonIrradianceOverPi = evaluateSurfaceDirectMoonLighting(
        atmosphereDirectTransmittanceTexture, atmosphereLookupUniforms, uniforms, surfacePointMeters,
        chartPositionMeters, surfaceElevationMeters, surfaceElevationMeters, radialUpUnit, surfaceNormalUnit,
        planetRadiusMeters, clipmapOuterFadeWeight, baseClipmapRingIndex, atmospherePressureScale, 1.0, 0.0, sunlight,
        directLunarLightTint, moonDirectionUnit, unusedDirectMoonTransmittance, horizonShadowStartDistanceMeters,
        virtualMoonShadowVisibility);
#endif

    float terrainSkyVisibility = 1.0;
    float3 unifiedBounceIrradiance = float3(0.0, 0.0, 0.0);
    if (!isDynamicVoxel && clipmapOuterFadeWeight > 0.0) {
        samplePreintegratedTerrainOcclusionAndBounce(
            uniforms.surfaceClipmap, chartPositionMeters, radialUpUnit, surfaceNormalUnit, clipmapOuterFadeWeight,
            baseClipmapRingIndex, terrainSkyVisibility, unifiedBounceIrradiance);
    }

    const float upwardFacing = 0.5 + 0.5 * dot(bentAmbientNormalUnit, radialUpUnit);
    const float effectiveAmbientOcclusion = isDynamicVoxel ? 1.0 : lerp(0.18, 1.0, terrainSkyVisibility);
    const float solarZenithCosine = clamp(dot(radialUpUnit, sunDirectionUnit), -1.0, 1.0);
    const float solarElevationFactor = smoothstep(-0.14, 0.22, solarZenithCosine) * solarEclipseVisibility;
    // Physical multi-bounce daylight ground/atmosphere interreflection floor (strictly zero at night, in vacuum, and
    // below horizon) so deeply shadowed downward overhang undersides retain natural dark rock tone instead of 0/255 soot.
    const float daylightMultiBounceAmbient =
        0.022 * atmosphericPresence * smoothstep(0.0, 0.25, solarZenithCosine) * solarEclipseVisibility *
        uniforms.solarIrradianceAndLightingOptions.x * effectiveAmbientOcclusion;
    const float baseAmbientIrradiance = (0.020 + 0.016 * upwardFacing) * effectiveAmbientOcclusion *
                                            lerp(1.0, 0.22, atmosphericPresence * solarElevationFactor) +
                                        daylightMultiBounceAmbient;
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
            surfacePointMeters, bentAmbientNormalUnit, sunDirectionUnit, planetRadiusMeters,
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
        atmosphereDirectTransmittanceTexture, atmosphereLookupUniforms, surfacePointMeters, bentAmbientNormalUnit,
        sunDirectionUnit, planetRadiusMeters, uniforms.solarIrradianceAndLightingOptions.w, atmospherePressureScale,
        uniforms.localObserverAndSolarRadiusRadians.w, uniforms.solarIrradianceAndLightingOptions.x,
        solarElevationFactor, horizonSkyVisibility, effectiveAmbientOcclusion, uniforms.atmosphericOptics,
        directSunTransmittance, atmosphericSkyDomeBoost);
#endif

    const float baseAmbientOcclusion = sparseSdfConeActive ? precomputedSparseSdfConeOcclusion : 1.0;
    const float screenSpaceAmbientOcclusion = visibilityBitmaskOcclusionActive
        ? lerp(0.22, 1.0, saturate(visibilityBitmaskOcclusion))
        : lerp(0.35, 1.0, screenSpaceSkyVisibility);
    const float ambientOcclusion = min(baseAmbientOcclusion, screenSpaceAmbientOcclusion);

    DeferredSurfaceLightingContext context;
    context.sunDirectionUnit = sunDirectionUnit;
    context.directSolarIrradianceOverPi = directSunTransmittance *
        (referenceSolarIrradianceOverPi * directSolarVisibility * uniforms.solarIrradianceAndLightingOptions.x);
    context.moonDirectionUnit = moonDirectionUnit;
    context.directMoonIrradianceOverPi = directMoonIrradianceOverPi;
    context.diffuseSkyAndBounceIrradiance =
        float3(baseAmbientIrradiance + daylightSkyDomeIrradiance) + atmosphericSkyDomeBoost + unifiedBounceIrradiance;
    context.screenSpaceMicroBounceIrradiance = visibilityBitmaskOcclusionActive
        ? max(visibilityBitmaskMicroBounceRgb, float3(0.0, 0.0, 0.0))
        : float3(0.0, 0.0, 0.0);
    context.flashlightSample = evaluateSurfaceFlashlightLightSample(
        surfaceOffsetFromEyeMeters, uniforms.flashlightOriginOffsetAndRangeMeters, uniforms.flashlightDirectionAndPower,
        uniforms.flashlightConeAndReferenceDistance);
    context.ambientOcclusion = ambientOcclusion;
    context.lunarIrradianceScale = lunarIrradianceScale;
    context.atmospherePressureScale = atmospherePressureScale;
    return context;
}
