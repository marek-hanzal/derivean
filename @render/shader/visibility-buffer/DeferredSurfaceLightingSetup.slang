// Cohesive deferred surface lighting setup (286 lines): evaluates solar eclipse visibility (dead-stripped in
// FastFroxel and FastDaylightTerrainTile PSOs), Clipmap Virtual Shadow Maps (0.5 m..50 km) blended with 18-step
// clipmap horizon + Band A 3D SDF cone soft shadows, 2-channel Beer Volumetric Shadow Maps (#805), Eddington overcast
// diffuse sky-dome transition (#624), contact-shadow exact early-out, Visibility Bitmask AO & 1-bounce micro-bounce,
// direct lunar irradiance, preintegrated clipmap sky/bounce, aurora/airglow GI, transmittance, and flashlight.
#pragma once

#include "planet-surface/SurfaceFragmentLightingCommon.slang"
#include "virtual-shadow-maps/SampleVirtualShadowMap.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"
#include "volumetric-shadows/SampleVolumetricBeerShadowMap.slang"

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

// Lightweight pre-pass helper providing sun direction and horizon/eclipse visibility without linking heavy eclipse
// overlap integration into FastFroxel, FastDaylightTerrainTile, or Clay PSOs.
SurfaceSolarEclipseContext evaluateDeferredSolarDirectionAndVisibility(
    PlanetSurfaceUniforms uniforms, float3 planetCenteredPosition, float3 radialUpUnit
) {
#ifdef DERIVEAN_DEFERRED_FAST_FROXEL_ONLY
    SurfaceSolarEclipseContext context;
    const bool hasSolarDisc = uniforms.localEclipseGeometry.sunCenterAndRadius.w > 0.0;
    const float3 toSun = uniforms.localEclipseGeometry.sunCenterAndRadius.xyz - planetCenteredPosition;
    context.sunDirectionUnit = hasSolarDisc ? normalize(toSun) : uniforms.localSunAndCellsPerSide.xyz;
    context.horizonFraction = hasSolarDisc
        ? evaluateSolarDiscHorizonFraction(toSun, uniforms.localEclipseGeometry.sunCenterAndRadius.w, radialUpUnit)
        : (dot(radialUpUnit, context.sunDirectionUnit) > 0.0 ? 1.0 : 0.0);
    context.solarEclipseVisibility = 1.0;
    return context;
#else
    return evaluateSurfaceSolarEclipseContext(uniforms, planetCenteredPosition, radialUpUnit);
#endif
}

DeferredSurfaceLightingContext evaluateDeferredSurfaceLightingContext(
    PlanetSurfaceUniforms uniforms, AtmosphereLookupSamplingUniforms atmosphereLookupUniforms,
    VirtualShadowMapUniforms virtualShadowMapUniforms, SurfaceSolarEclipseContext solarContext,
    bool sparseSdfBandAActive, float precomputedSparseSdfConeShadow, float precomputedSparseSdfConeOcclusion,
    float screenSpaceContactShadow, float3 bentAmbientNormalUnit, float screenSpaceSkyVisibility,
    bool visibilityBitmaskOcclusionActive, float visibilityBitmaskOcclusion, float3 visibilityBitmaskMicroBounceRgb,
    bool radianceCascadesActive, float3 radianceCascadesIndirectRgb, float3 auroraAmbientIrradianceRgb,
    Sampler2D<half4> atmosphereDirectTransmittanceTexture, Sampler2D virtualShadowPhysicalAtlasTexture,
    VirtualShadowPageTableReadBuffer virtualShadowPageTableBuffer,
    VolumetricBeerShadowReadBuffer volumetricBeerShadowBuffer, uint channelIdentifier,
    bool isThreeDimensionalSurfel, bool isDynamicVoxel, bool isVegetationTuft, float2 screenPositionPixels,
    float3 anchorPointMeters, float3 surfacePointMeters, float3 surfaceOffsetFromEyeMeters, float surfaceRadiusMeters,
    float planetRadiusMeters, float3 radialUpUnit, float3 surfaceNormalUnit, float3 materialCoordinatesMeters,
    float eyeDistanceMeters, bool shadingNormalFacesSun = true
) {
    const float2 chartPositionMeters = materialCoordinatesMeters.xz;
    const float surfaceElevationMeters = materialCoordinatesMeters.y;
#ifdef DERIVEAN_DEFERRED_FAST_DAYLIGHT_TERRAIN_TILE
    const bool laneIsDynamicVoxel = false;
    const bool laneIsVegetationTuft = false;
    const bool sparseSdfConeActive = false;
#else
    const bool laneIsDynamicVoxel = isDynamicVoxel;
    const bool laneIsVegetationTuft = isVegetationTuft;
    const bool sparseSdfConeActive = sparseSdfBandAActive && eyeDistanceMeters < 44.0;
#endif
    const float clipmapOuterFadeWeight =
        laneIsDynamicVoxel ? 0.0 : computeClipmapOuterFadeWeight(uniforms.surfaceClipmap, chartPositionMeters);
    const int baseClipmapRingIndex =
        clipmapOuterFadeWeight > 0.0 ? resolveBaseClipmapRing(uniforms.surfaceClipmap, chartPositionMeters) : 4;
    const bool virtualShadowActive = virtualShadowMapUniforms.lightDirectionAndActiveSelector.w > 0.5 &&
                                     virtualShadowMapUniforms.sunElevationFadeAndFadeEndMeters.x > 1.0e-4;
    const float horizonShadowStartDistanceMeters = virtualShadowActive ? 24.0 : 0.0;
    const float3 shadowEvaluationNormalUnit = laneIsVegetationTuft ? radialUpUnit : surfaceNormalUnit;
    const float atmospherePressureScale = uniforms.solarIrradianceAndLightingOptions.z;

    const float3 sunDirectionUnit = solarContext.sunDirectionUnit;
    const float horizonFraction = solarContext.horizonFraction;
    const float solarEclipseVisibility = solarContext.solarEclipseVisibility;
    const float rawSolarFacing = dot(surfaceNormalUnit, sunDirectionUnit);

    const VolumetricBeerShadowEvaluation beerShadow = (atmospherePressureScale > 0.0)
        ? evaluateVolumetricBeerShadowAtChartOffset(volumetricBeerShadowBuffer, surfaceOffsetFromEyeMeters)
        : (VolumetricBeerShadowEvaluation)0;
    const float beerShadowTransmittance = (atmospherePressureScale > 0.0) ? beerShadow.transmittance : 1.0;
    const float beerShadowCoverageWeight = (atmospherePressureScale > 0.0) ? beerShadow.mapCoverageWeight : 0.0;

    float directSolarVisibility = horizonFraction * solarEclipseVisibility;
    const bool contactShadowZero = (rawSolarFacing > 0.0) && (screenSpaceContactShadow <= 0.0);
    if (contactShadowZero || !shadingNormalFacesSun) {
        directSolarVisibility = 0.0;
    } else if (directSolarVisibility > 0.0 && (rawSolarFacing > -0.06 || laneIsVegetationTuft)) {
        float3 macroShadowAnchorPointMeters = anchorPointMeters;
        float macroShadowElevationMeters = surfaceElevationMeters;
#ifndef DERIVEAN_DEFERRED_FAST_DAYLIGHT_TERRAIN_TILE
        if (sparseSdfConeActive &&
            (channelIdentifier == visibilityChannelSparseSignedDistanceField || isThreeDimensionalSurfel)) {
            const float sdfConeBiasFade = 1.0 - smoothstep(28.0, 44.0, eyeDistanceMeters);
            const float macroShadowBiasMeters = 2.0 * sdfConeBiasFade;
            macroShadowAnchorPointMeters += (radialUpUnit + sunDirectionUnit) * macroShadowBiasMeters;
            macroShadowElevationMeters += macroShadowBiasMeters;
        }
#endif
        float directionalShadowVisibility = evaluateSurfaceDirectionalShadowVisibility(
            uniforms, chartPositionMeters, macroShadowElevationMeters, surfaceElevationMeters, radialUpUnit,
            sunDirectionUnit, planetRadiusMeters, uniforms.localObserverAndSolarRadiusRadians.w,
            clipmapOuterFadeWeight, baseClipmapRingIndex, atmospherePressureScale, horizonShadowStartDistanceMeters,
            beerShadowTransmittance, beerShadowCoverageWeight);
        if (virtualShadowActive && directionalShadowVisibility > 1.0e-3) {
            const float virtualShadowVisibility = evaluateVirtualShadowMapVisibility(
                virtualShadowPhysicalAtlasTexture, virtualShadowMapUniforms, virtualShadowPageTableBuffer, 1.0,
                macroShadowAnchorPointMeters, shadowEvaluationNormalUnit, sunDirectionUnit, screenPositionPixels,
                eyeDistanceMeters);
            directionalShadowVisibility = min(directionalShadowVisibility, virtualShadowVisibility);
        }
#ifndef DERIVEAN_DEFERRED_FAST_DAYLIGHT_TERRAIN_TILE
        if (sparseSdfConeActive && directionalShadowVisibility > 1.0e-3 &&
            (rawSolarFacing > 0.0 || laneIsVegetationTuft)) {
            directionalShadowVisibility = min(directionalShadowVisibility, precomputedSparseSdfConeShadow);
        }
#endif
        if (rawSolarFacing > 0.0) {
            directionalShadowVisibility = min(directionalShadowVisibility, screenSpaceContactShadow);
        }
        directSolarVisibility *= directionalShadowVisibility;
    }
    const float sunlight = directSolarVisibility * saturate(rawSolarFacing);
    const float atmosphericPresence = smoothstep(0.0, 0.25, atmospherePressureScale);
    float3 moonDirectionUnit = float3(0.0, 1.0, 0.0);
    const float surfaceAltitudeMeters = max(0.0, surfaceRadiusMeters - planetRadiusMeters);
#ifdef DERIVEAN_DEFERRED_FAST_DAYLIGHT_TERRAIN_TILE
    const float lunarIrradianceScale = 0.0;
    const float3 directMoonIrradianceOverPi = float3(0.0, 0.0, 0.0);
#else
    const float3 directLunarLightTint =
        evaluateSurfaceLunarLightTintRgb(uniforms.cascadeAnchorSurfacePointAndReserved.w, atmospherePressureScale);
    const float lunarIrradianceScale = uniforms.localMoonDirectionAndIrradianceScale.w;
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
#endif

    float terrainSkyVisibility = 1.0;
    float3 unifiedBounceIrradiance = float3(0.0, 0.0, 0.0);
    if (!laneIsDynamicVoxel && clipmapOuterFadeWeight > 0.0) {
        samplePreintegratedTerrainOcclusionAndBounce(
            uniforms.surfaceClipmap, chartPositionMeters, radialUpUnit, surfaceNormalUnit, clipmapOuterFadeWeight,
            baseClipmapRingIndex, terrainSkyVisibility, unifiedBounceIrradiance);
    }

    const float upwardFacing = 0.5 + 0.5 * dot(bentAmbientNormalUnit, radialUpUnit);
    const float effectiveAmbientOcclusion = laneIsDynamicVoxel ? 1.0 : lerp(0.18, 1.0, terrainSkyVisibility);
    const float solarZenithCosine = clamp(dot(radialUpUnit, sunDirectionUnit), -1.0, 1.0);
    const float solarElevationFactor = smoothstep(-0.14, 0.22, solarZenithCosine) * solarEclipseVisibility;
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
    atmosphericSkyDomeBoost = applySurfaceOvercastSkyDomeTransition(
        atmosphericSkyDomeBoost, uniforms, atmospherePressureScale, solarZenithCosine, beerShadowCoverageWeight,
        beerShadow.eddingtonDiffuseTransmission, 0.42 + 0.58 * upwardFacing, effectiveAmbientOcclusion,
        solarEclipseVisibility);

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
        float3(baseAmbientIrradiance + daylightSkyDomeIrradiance) + atmosphericSkyDomeBoost + unifiedBounceIrradiance +
        auroraAmbientIrradianceRgb * effectiveAmbientOcclusion;
    const float3 sanitizedBitmaskMicroBounceRgb = visibilityBitmaskOcclusionActive
        ? max(visibilityBitmaskMicroBounceRgb, float3(0.0, 0.0, 0.0))
        : float3(0.0, 0.0, 0.0);
    const float3 sanitizedRadianceCascadesRgb = radianceCascadesActive
        ? (max(radianceCascadesIndirectRgb, float3(0.0, 0.0, 0.0)) * lerp(0.35, 1.0, ambientOcclusion))
        : float3(0.0, 0.0, 0.0);
    context.screenSpaceMicroBounceIrradiance = radianceCascadesActive
        ? max(sanitizedRadianceCascadesRgb, sanitizedBitmaskMicroBounceRgb * 0.5)
        : sanitizedBitmaskMicroBounceRgb;
#ifdef DERIVEAN_DEFERRED_FAST_DAYLIGHT_TERRAIN_TILE
    context.flashlightSample.directionToLightUnit = float3(0.0, 1.0, 0.0);
    context.flashlightSample.incidentIrradianceRgb = float3(0.0, 0.0, 0.0);
    context.flashlightSample.valid = 0.0;
#else
    context.flashlightSample = evaluateSurfaceFlashlightLightSample(
        surfaceOffsetFromEyeMeters, uniforms.flashlightOriginOffsetAndRangeMeters, uniforms.flashlightDirectionAndPower,
        uniforms.flashlightConeAndReferenceDistance);
#endif
    context.ambientOcclusion = ambientOcclusion;
    context.lunarIrradianceScale = lunarIrradianceScale;
    context.atmospherePressureScale = atmospherePressureScale;
    return context;
}
