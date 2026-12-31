// Shared deferred surface lighting setup: evaluates solar eclipse visibility, 4-cascade + 18-step clipmap + Band A
// 3D SDF cone soft shadows, direct lunar irradiance, preintegrated clipmap sky/bounce GI, atmospheric transmittance +
// sky-dome irradiance, flashlight illumination, and GTAO + 3D SDF cone crevice ambient occlusion.
#pragma once

#include "planet-surface/SurfaceFragmentLightingCommon.slang"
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
    CascadeShadowShaderUniforms cascadeShadowUniforms, bool sparseSdfBandAActive, float precomputedSparseSdfConeShadow,
    float precomputedSparseSdfConeOcclusion, Sampler2D atmosphereDirectTransmittanceTexture,
    Sampler2DArray cascadeShadowDepthArray, Sampler2D screenSpaceAmbientOcclusionTexture,
    Sampler2D sdfGlobalIlluminationTexture, uint channelIdentifier,
    bool isThreeDimensionalSurfel, bool isDynamicVoxel, bool isVegetationTuft, float2 screenPositionPixels,
    float3 surfacePointMeters, float3 surfaceOffsetFromEyeMeters, float surfaceRadiusMeters, float planetRadiusMeters,
    float3 radialUpUnit, float3 planetCenteredPosition, float3 surfaceNormalUnit, float3 materialCoordinatesMeters,
    float eyeDistanceMeters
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
    const bool sparseSdfConeActive = sparseSdfBandAActive && eyeDistanceMeters < 44.0;

    float directSolarVisibility = horizonFraction * solarEclipseVisibility;
    if (directSolarVisibility > 0.0 && (rawSolarFacing > -0.06 || isVegetationTuft)) {
        // For Band A Sparse SDF & 3D Surfel pixels, bias the 2.5D macro cascade shadow query slightly outward along
        // up+sun so coarse heightfield triangles never self-shadow 3D-carved recesses/overhangs/crevasses, while tall
        // distant ridges (>5 m) still cast full 4.8 km macro shadows and half-res SDF cone tracing supplies 0..44 m shadows!
        const bool isSparseSdfOrSurfelSurface =
            channelIdentifier == visibilityChannelSparseSignedDistanceField || isThreeDimensionalSurfel;
        const float sdfConeBiasFade = sparseSdfConeActive ? (1.0 - smoothstep(28.0, 44.0, eyeDistanceMeters)) : 0.0;
        const float macroCascadeBiasMeters = isSparseSdfOrSurfelSurface ? (2.5 * sdfConeBiasFade) : 0.0;
        // On near-vertical cliff faces, coarse Band B meshlet shadow triangles deviate from curved SDF/clipmap rock
        // faces at grazing light; shift receiver outward along cliff normal ONLY on steep walls (0 on flat ground!).
        const float steepWallShadowMask =
            1.0 - smoothstep(0.20, 0.62, abs(dot(shadowEvaluationNormalUnit, radialUpUnit)));
        const float grazingSolarMask = 1.0 - smoothstep(0.08, 0.52, saturate(rawSolarFacing));
        const float steepWallShadowOffsetMeters =
            steepWallShadowMask * (0.45 + 1.25 * grazingSolarMask) * clamp(eyeDistanceMeters * 0.0085, 0.35, 2.4);
        const float3 macroShadowSurfaceOffset =
            surfaceOffsetFromEyeMeters + (radialUpUnit + sunDirectionUnit) * macroCascadeBiasMeters +
            (shadowEvaluationNormalUnit + sunDirectionUnit * 0.35) * steepWallShadowOffsetMeters;
        const float macroShadowElevationMeters =
            surfaceElevationMeters + macroCascadeBiasMeters + steepWallShadowOffsetMeters * 0.25;
        float directionalShadowVisibility = evaluateSurfaceDirectionalShadowVisibility(
            cascadeShadowDepthArray, cascadeShadowUniforms, uniforms, chartPositionMeters, macroShadowElevationMeters,
            macroShadowElevationMeters, radialUpUnit, macroShadowSurfaceOffset, shadowEvaluationNormalUnit,
            sunDirectionUnit, screenPositionPixels, planetRadiusMeters, uniforms.localObserverAndSolarRadiusRadians.w,
            clipmapOuterFadeWeight, baseClipmapRingIndex, horizonShadowStartDistanceMeters, 1.0,
            atmospherePressureScale);
        if (sparseSdfConeActive && directionalShadowVisibility > 1.0e-3 && (rawSolarFacing > 0.0 || isVegetationTuft)) {
            directionalShadowVisibility = min(directionalShadowVisibility, precomputedSparseSdfConeShadow);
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

    // Smooth Band A (0..135 m) handoff from half-resolution 1-bounce 3D SDF cone-traced GI into macro
    // SurfaceLightingClipmap irradiance & horizon sky occlusion (energy-conserving transmission composition).
    const float bandAGlobalIlluminationWeight =
        (cascadeShadowUniforms.screenOcclusionCoordinateScaleAndActive.w > 0.5 && !isDynamicVoxel &&
         channelIdentifier != visibilityChannelOpaqueFluid)
            ? (1.0 - smoothstep(110.0, 135.0, eyeDistanceMeters))
            : 0.0;
    if (bandAGlobalIlluminationWeight > 1.0e-4) {
        const float2 globalIlluminationCoordinate =
            screenPositionPixels * cascadeShadowUniforms.screenOcclusionCoordinateScaleAndActive.xy;
        const float4 sdfGlobalIlluminationSample =
            sdfGlobalIlluminationTexture.SampleLevel(globalIlluminationCoordinate, 0.0);
        const float3 sdfBounceIrradiance = max(sdfGlobalIlluminationSample.rgb, float3(0.0, 0.0, 0.0));
        const float sdfSkyVisibility = saturate(sdfGlobalIlluminationSample.a);
        // Preserve multi-bounce sky-interreflection floor (0.18) alongside GTAO + local 3D cone crevice AO so deep
        // overhangs & arches attenuate sky ambient cleanly (~85% drop) without crushing shadowed dark humus to 0/255.
        const float flooredSdfSkyVisibility = lerp(0.18, 1.0, sdfSkyVisibility);
        terrainSkyVisibility = lerp(
            terrainSkyVisibility, min(terrainSkyVisibility, flooredSdfSkyVisibility), bandAGlobalIlluminationWeight);
        unifiedBounceIrradiance = lerp(
            unifiedBounceIrradiance, sdfBounceIrradiance + sdfSkyVisibility * unifiedBounceIrradiance,
            bandAGlobalIlluminationWeight);
    }

    const float upwardFacing = 0.5 + 0.5 * dot(surfaceNormalUnit, radialUpUnit);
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
        screenSpaceOcclusion = min(screenSpaceOcclusion, precomputedSparseSdfConeOcclusion);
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
