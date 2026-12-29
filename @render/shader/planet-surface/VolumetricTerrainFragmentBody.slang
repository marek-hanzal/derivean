// Cohesion note (~369 lines): unified dielectric terrain fragment shading body instantiated in two specialized PSOs:
// 1. VolumetricTerrainTerrestrialFroxel.frag.slang (DERIVEAN_TERRAIN_FAST_FROXEL_ONLY=1): lean 6,942-MSL-line (84.3 KB)
//    terrestrial PSO using the 64x36x32 aerial+cloud+cirrus froxel LUT and 256x64 direct transmittance LUT with ZERO
//    3D cloud/cirrus/atmosphere raymarching and ZERO SplitMix64 magma Voronoi for higher Apple Silicon occupancy.
// 2. VolumetricTerrain.frag.slang (default): full fallback PSO with molten crust hierarchy, solar-eclipse penumbra
//    raymarching, and ultra-far (>256 km) orbital atmospheric shell integration.
#pragma once

#include "planet-surface/SurfaceDielectricShading.slang"
#include "planet-surface/SurfaceEmissionRadiance.slang"
#include "planet-surface/SurfaceFlashlight.slang"
#include "planet-surface/SurfaceLightingClipmap.slang"
#include "planet-surface/SurfaceVolumetricMatterShading.slang"
#include "world/CloudShadows.slang"

#ifdef DERIVEAN_TERRAIN_FAST_FROXEL_ONLY
#include "eclipse-light/SolarDiscVisibility.slang"
#include "planet-surface/AtmosphereLookupUniforms.slang"
#include "planet-surface/SurfaceCascadeShadowSampling.slang"
#include "planet-surface/SurfaceValleyHaze.slang"
#include "world/CameraDisplayTransform.slang"
#include "world/SurfaceAtmosphericLighting.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space3);
ConstantBuffer<AtmosphereLookupSamplingUniforms> atmosphereLookupUniforms : register(b1, space3);
ConstantBuffer<CascadeShadowShaderUniforms> cascadeShadowUniforms : register(b2, space3);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
ConstantBuffer<AtmosphereLookupSamplingUniforms> atmosphereLookupUniforms;
ConstantBuffer<CascadeShadowShaderUniforms> cascadeShadowUniforms;
#endif
#else
#include "planet-surface/SurfaceFragmentLightingCommon.slang"
#include "planet-surface/SurfaceFragmentUniformBindings.slang"
#include "three-band-terrain/UnifiedArchetypeMagmaShading.slang"

[[vk::binding(3, 2)]] Sampler3D volumetricCloudShapeTexture : register(t3, space2) : register(s3, space2);
[[vk::binding(4, 2)]] Sampler3D volumetricCloudDetailTexture : register(t4, space2) : register(s4, space2);
#endif

[[vk::binding(5, 2)]] Sampler3D aerialPerspectiveInscatterTexture : register(t5, space2) : register(s5, space2);
[[vk::binding(6, 2)]] Sampler3D aerialPerspectiveOpticalDepthTexture : register(t6, space2) : register(s6, space2);
[[vk::binding(7, 2)]] Sampler2D atmosphereDirectTransmittanceTexture : register(t7, space2) : register(s7, space2);
[[vk::binding(8, 2)]] Sampler2DArray cascadeShadowDepthArray : register(t8, space2) : register(s8, space2);
[[vk::binding(9, 2)]] Sampler2D screenSpaceAmbientOcclusionTexture : register(t9, space2) : register(s9, space2);

#ifdef DERIVEAN_TERRAIN_FAST_FROXEL_ONLY
float evaluateFastTerrestrialDirectionalShadowVisibility(
    float2 chartPositionMeters, float surfaceElevationMeters, float3 radialUpUnit, float3 surfaceOffsetFromEyeMeters,
    float3 shadingNormalUnit, float3 lightDirectionUnit, float2 pixelPosition, float planetRadiusMeters,
    float lightAngularRadiusRadians, float clipmapOuterFadeWeight, int baseClipmapRingIndex,
    float horizonShadowStartDistanceMeters, float casterIdentifier, float atmospherePressureScale
) {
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

    float terrainShadow = evaluateCascadeShadowVisibility(
        cascadeShadowDepthArray, cascadeShadowUniforms, casterIdentifier, surfaceOffsetFromEyeMeters,
        shadingNormalUnit, lightDirectionUnit, pixelPosition);
    if (terrainShadow <= 1.0e-4) {
        return 0.0;
    }
    terrainShadow = min(terrainShadow, evaluateSurfaceHorizonShadow(
        uniforms.surfaceClipmap, chartPositionMeters, surfaceElevationMeters, radialUpUnit, lightDirectionUnit,
        planetRadiusMeters, lightAngularRadiusRadians, clipmapOuterFadeWeight, baseClipmapRingIndex, 18,
        resolvedHorizonStartDistanceMeters, uniforms.maximumPlanetaryReliefMeters));
    if (terrainShadow > 1.0e-4 && atmospherePressureScale > 0.0) {
        terrainShadow *= evaluateSurfaceChartCloudShadow(
            radialUpUnit, lightDirectionUnit, uniforms.chartEastWorldAndReserved.xyz,
            uniforms.chartUpWorldAndReserved.xyz, uniforms.chartSouthWorldAndReserved.xyz, planetRadiusMeters,
            surfaceElevationMeters, uniforms.atmosphericOptics);
    }
    return terrainShadow;
}
#endif

[shader("fragment")]
float4 fragmentMain(VolumetricTerrainVertexOutput input) : SV_Target {
    // Keep EVERY screen-space derivative strictly in uniform control flow before any lighting or shadow branch.
    const float3 materialDerivativeX = ddx(input.materialCoordinatesMeters);
    const float3 materialDerivativeY = ddy(input.materialCoordinatesMeters);
    const float3 worldPositionDerivativeX = ddx(input.surfaceOffsetFromEyeMeters);
    const float3 worldPositionDerivativeY = ddy(input.surfaceOffsetFromEyeMeters);
    const float3 worldNormalDerivativeX = ddx(input.worldCurvedNormal);
    const float3 worldNormalDerivativeY = ddy(input.worldCurvedNormal);
    const float stratigraphicOffsetDerivativeX = ddx(input.moltenCrustParameters.z);
    const float stratigraphicOffsetDerivativeY = ddy(input.moltenCrustParameters.z);

    const float planetRadiusMeters = max(uniforms.eyeMetersAndRadius.w, 1.0);
    const float3 surfacePointMeters = input.surfaceOffsetFromEyeMeters + uniforms.localObserverAndSolarRadiusRadians.xyz;
    const float surfaceRadiusMeters = max(length(surfacePointMeters), 1.0);
    const float3 radialUp = surfacePointMeters / surfaceRadiusMeters;
    const float3 planetCenteredPosition = surfacePointMeters / planetRadiusMeters;
    const float3 surfaceNormal = normalize(input.worldCurvedNormal);
    const float2 chartPositionMeters = input.materialCoordinatesMeters.xz;
    const float surfaceElevationMeters = input.materialCoordinatesMeters.y;
    const float eyeDistanceMeters = length(input.surfaceOffsetFromEyeMeters);
    const float3 viewDirectionUnit = -input.surfaceOffsetFromEyeMeters / max(eyeDistanceMeters, 1.0e-5);

    const float clipmapOuterFadeWeight = computeClipmapOuterFadeWeight(uniforms.surfaceClipmap, chartPositionMeters);
    const int baseClipmapRingIndex =
        clipmapOuterFadeWeight > 0.0 ? resolveBaseClipmapRing(uniforms.surfaceClipmap, chartPositionMeters) : 4;
    const float horizonShadowStartDistanceMeters = cascadeShadowUniforms.activeAndBlendParameters.x > 0.5 ? 24.0 : 0.0;
    const float atmospherePressureScale = uniforms.solarIrradianceAndLightingOptions.z;

#ifdef DERIVEAN_TERRAIN_FAST_FROXEL_ONLY
    const bool hasSolarDisc = uniforms.localEclipseGeometry.sunCenterAndRadius.w > 0.0;
    const float3 toSun = uniforms.localEclipseGeometry.sunCenterAndRadius.xyz - planetCenteredPosition;
    const float3 sunDirection = hasSolarDisc ? normalize(toSun) : uniforms.localSunAndCellsPerSide.xyz;
    const float horizonFraction = hasSolarDisc
        ? evaluateSolarDiscHorizonFraction(toSun, uniforms.localEclipseGeometry.sunCenterAndRadius.w, radialUp)
        : (dot(radialUp, sunDirection) > 0.0 ? 1.0 : 0.0);
    const float solarEclipseVisibility = 1.0;

    const float rawSolarFacing = dot(surfaceNormal, sunDirection);
    float directSolarVisibility = horizonFraction;
    if (directSolarVisibility > 0.0 && rawSolarFacing > -0.06) {
        directSolarVisibility *= evaluateFastTerrestrialDirectionalShadowVisibility(
            chartPositionMeters, surfaceElevationMeters, radialUp, input.surfaceOffsetFromEyeMeters, surfaceNormal,
            sunDirection, input.clipPosition.xy, planetRadiusMeters, uniforms.localObserverAndSolarRadiusRadians.w,
            clipmapOuterFadeWeight, baseClipmapRingIndex, horizonShadowStartDistanceMeters, 1.0,
            atmospherePressureScale);
    }
    const float sunlight = directSolarVisibility * saturate(rawSolarFacing);

    const float atmosphericPresence = smoothstep(0.0, 0.25, atmospherePressureScale);
    const float3 directLunarLightTint = lerp(
        float3(0.90, 0.94, 1.00), float3(1.00, 0.28, 0.08),
        saturate(uniforms.cascadeAnchorSurfacePointAndReserved.w) * atmosphericPresence);
    float3 moonDirectionUnit = float3(0.0, 1.0, 0.0);
    float3 directMoonIrradianceOverPi = float3(0.0, 0.0, 0.0);
    const float lunarIrradianceScale = uniforms.localMoonDirectionAndIrradianceScale.w;
    const float moonDirectionLength = length(uniforms.localMoonDirectionAndIrradianceScale.xyz);
    const float surfaceAltitudeMeters = max(0.0, surfaceRadiusMeters - planetRadiusMeters);
    if (lunarIrradianceScale > 1.0e-5 && moonDirectionLength > 1.0e-5) {
        moonDirectionUnit = uniforms.localMoonDirectionAndIrradianceScale.xyz / moonDirectionLength;
        float directMoonVisibility = smoothstep(-0.02, 0.04, dot(radialUp, moonDirectionUnit));
        if (directMoonVisibility > 0.0 && dot(surfaceNormal, moonDirectionUnit) > -0.06 && sunlight < 0.05) {
            directMoonVisibility *= evaluateFastTerrestrialDirectionalShadowVisibility(
                chartPositionMeters, surfaceElevationMeters, radialUp, input.surfaceOffsetFromEyeMeters, surfaceNormal,
                moonDirectionUnit, input.clipPosition.xy, planetRadiusMeters, 0.0085, clipmapOuterFadeWeight,
                baseClipmapRingIndex, horizonShadowStartDistanceMeters, 2.0, atmospherePressureScale);
        }
        if (directMoonVisibility > 0.0) {
            const float3 moonTransmittance = atmospherePressureScale > 0.0
                ? sampleAtmosphereDirectTransmittanceLookup(
                      atmosphereDirectTransmittanceTexture, surfaceAltitudeMeters,
                      clamp(dot(radialUp, moonDirectionUnit), -1.0, 1.0), planetRadiusMeters,
                      uniforms.solarIrradianceAndLightingOptions.w)
                : float3(1.0, 1.0, 1.0);
            directMoonIrradianceOverPi =
                directLunarLightTint * moonTransmittance * (directMoonVisibility * lunarIrradianceScale);
        }
    }
#else
    const SurfaceSolarEclipseContext solarContext =
        evaluateSurfaceSolarEclipseContext(uniforms, planetCenteredPosition, radialUp);
    const float3 sunDirection = solarContext.sunDirectionUnit;
    const float horizonFraction = solarContext.horizonFraction;
    const float solarEclipseVisibility = solarContext.solarEclipseVisibility;

    const float rawSolarFacing = dot(surfaceNormal, sunDirection);
    float directSolarVisibility = horizonFraction * solarEclipseVisibility;
    if (directSolarVisibility > 0.0 && rawSolarFacing > -0.06) {
        directSolarVisibility *= evaluateSurfaceDirectionalShadowVisibility(
            cascadeShadowDepthArray, cascadeShadowUniforms, uniforms, chartPositionMeters, surfaceElevationMeters,
            surfaceElevationMeters, radialUp, input.surfaceOffsetFromEyeMeters, surfaceNormal, sunDirection,
            input.clipPosition.xy, planetRadiusMeters, uniforms.localObserverAndSolarRadiusRadians.w,
            clipmapOuterFadeWeight, baseClipmapRingIndex, horizonShadowStartDistanceMeters, 1.0,
            atmospherePressureScale);
    }
    const float sunlight = directSolarVisibility * saturate(rawSolarFacing);

    const float3 directLunarLightTint = evaluateSurfaceLunarLightTintRgb(
        uniforms.cascadeAnchorSurfacePointAndReserved.w, atmospherePressureScale);
    float3 moonDirectionUnit = float3(0.0, 1.0, 0.0);
    float3 unusedDirectMoonTransmittance = float3(-1.0, -1.0, -1.0);
    const float3 directMoonIrradianceOverPi = evaluateSurfaceDirectMoonLighting(
        atmosphereDirectTransmittanceTexture, atmosphereLookupUniforms, cascadeShadowDepthArray, cascadeShadowUniforms,
        uniforms, surfacePointMeters, chartPositionMeters, surfaceElevationMeters, surfaceElevationMeters, radialUp,
        input.surfaceOffsetFromEyeMeters, surfaceNormal, input.clipPosition.xy, planetRadiusMeters,
        clipmapOuterFadeWeight, baseClipmapRingIndex, horizonShadowStartDistanceMeters, atmospherePressureScale, 1.0,
        0.0, sunlight, directLunarLightTint, moonDirectionUnit, unusedDirectMoonTransmittance);
    const float atmosphericPresence = smoothstep(0.0, 0.25, atmospherePressureScale);
#endif

    float terrainSkyVisibility = 1.0;
    float3 unifiedBounceIrradiance = float3(0.0, 0.0, 0.0);
    samplePreintegratedTerrainOcclusionAndBounce(
        uniforms.surfaceClipmap, chartPositionMeters, radialUp, surfaceNormal, clipmapOuterFadeWeight,
        baseClipmapRingIndex, terrainSkyVisibility, unifiedBounceIrradiance);

    const float upwardFacing = 0.5 + 0.5 * dot(surfaceNormal, radialUp);
    const float effectiveAmbientOcclusion = lerp(0.18, 1.0, terrainSkyVisibility);
    const float solarZenithCosine = clamp(dot(radialUp, sunDirection), -1.0, 1.0);
    const float solarElevationFactor = smoothstep(-0.14, 0.22, solarZenithCosine) * solarEclipseVisibility;
    const float baseAmbientIrradiance = (0.020 + 0.016 * upwardFacing) * effectiveAmbientOcclusion *
        lerp(1.0, 0.22, atmosphericPresence * solarElevationFactor);
    const float daylightSkyDomeIrradiance =
        0.020 * (1.0 - atmosphericPresence) * horizonFraction * uniforms.solarIrradianceAndLightingOptions.x *
        effectiveAmbientOcclusion;
    const float horizonSkyVisibility = terrainSkyVisibility * terrainSkyVisibility;
    float3 directSunTransmittance = float3(1.0, 1.0, 1.0);
    float3 atmosphericSkyDomeBoost = float3(0.0, 0.0, 0.0);
#ifdef DERIVEAN_TERRAIN_FAST_FROXEL_ONLY
    if (atmospherePressureScale > 0.0) {
        directSunTransmittance = sampleAtmosphereDirectTransmittanceLookup(
            atmosphereDirectTransmittanceTexture, surfaceAltitudeMeters, solarZenithCosine, planetRadiusMeters,
            uniforms.solarIrradianceAndLightingOptions.w);
        const float3 atmosphericSkyDomeTint = evaluateSurfaceAtmosphericSkyDomeTintFromTransmittance(
            surfacePointMeters, surfaceNormal, sunDirection, planetRadiusMeters,
            uniforms.solarIrradianceAndLightingOptions.w, uniforms.atmosphericOptics, horizonSkyVisibility,
            directSunTransmittance, atmosphereLookupUniforms.normalizedAfterglowAndReserved.xyz);
        const float3 thermalSkyDomeAmbient =
            evaluateThermalSkyDomeAmbient(uniforms.atmosphericOptics) * effectiveAmbientOcclusion;
        atmosphericSkyDomeBoost =
            atmosphericSkyDomeTint * (uniforms.atmosphericOptics.absorptionOpticalDepthAndSkyIrradianceBoost.w *
                                      solarElevationFactor * uniforms.solarIrradianceAndLightingOptions.x *
                                      effectiveAmbientOcclusion) +
            thermalSkyDomeAmbient;
    }
#else
    evaluateSurfaceAtmosphericDirectAndSkyIrradianceWithLookup(
        atmosphereDirectTransmittanceTexture, atmosphereLookupUniforms, surfacePointMeters, surfaceNormal,
        sunDirection, planetRadiusMeters, uniforms.solarIrradianceAndLightingOptions.w, atmospherePressureScale,
        uniforms.localObserverAndSolarRadiusRadians.w, uniforms.solarIrradianceAndLightingOptions.x,
        solarElevationFactor, horizonSkyVisibility, effectiveAmbientOcclusion, uniforms.atmosphericOptics,
        directSunTransmittance, atmosphericSkyDomeBoost);
#endif
    const float3 diffuseSkyAndBounceIrradiance =
        float3(baseAmbientIrradiance + daylightSkyDomeIrradiance) + atmosphericSkyDomeBoost + unifiedBounceIrradiance;
    const float3 directSolarIrradianceOverPi = directSunTransmittance *
        (referenceSolarIrradianceOverPi * directSolarVisibility * uniforms.solarIrradianceAndLightingOptions.x);

    const SurfaceFlashlightLightSample flashlightSample = evaluateSurfaceFlashlightLightSample(
        input.surfaceOffsetFromEyeMeters, uniforms.flashlightOriginOffsetAndRangeMeters,
        uniforms.flashlightDirectionAndPower, uniforms.flashlightConeAndReferenceDistance);

    const float screenSpaceOcclusion = sampleScreenSpaceAmbientOcclusion(
        screenSpaceAmbientOcclusionTexture, cascadeShadowUniforms, input.clipPosition.xy);

    float3 resolvedAlbedoRgb = float3(0.088, 0.076, 0.070);
    float3 resolvedShadingNormalUnit = surfaceNormal;
    float4 resolvedOpticalChannels = float4(0.76, 0.0, 1.0, 0.0);
    float resolvedUnresolvedNormalVariance = 0.0;
    float resolvedCavityAmbientOcclusion = 1.0;
    float resolvedDirectHeightMicroShadow = 1.0;
    float resolvedSnowCrystalSparkle = 0.0;
    float resolvedVegetationVelvetWeight = 0.0;
    float resolvedEmissionTemperatureKelvin = input.opticalStrataAndTemperature.w;
    float3 riftRimBounceRadianceRgb = float3(0.0, 0.0, 0.0);

#ifndef DERIVEAN_TERRAIN_FAST_FROXEL_ONLY
    const float moltenPlateWeight = saturate(input.moltenCrustParameters.x);
    const bool pureMoltenCrustPixel = magmaCrustUniforms.stateParameters.x > 0.5 && moltenPlateWeight >= 0.999;
    if (!pureMoltenCrustPixel) {
#endif
        const VolumetricMatterShadingResult matterShading = evaluateVolumetricMatterShading(
            input, surfaceNormal, radialUp, viewDirectionUnit, sunDirection, eyeDistanceMeters, screenSpaceOcclusion,
            materialDerivativeX, materialDerivativeY, worldPositionDerivativeX, worldPositionDerivativeY,
            worldNormalDerivativeX, worldNormalDerivativeY, stratigraphicOffsetDerivativeX,
            stratigraphicOffsetDerivativeY, uniforms.surfaceGrid, uniforms.surfaceWeatheringAndValleyHazeParameters);
        resolvedAlbedoRgb = matterShading.albedoRgb;
        resolvedShadingNormalUnit = matterShading.perturbedNormalUnit;
        resolvedOpticalChannels = matterShading.resolvedOpticalChannels;
        resolvedUnresolvedNormalVariance = matterShading.unresolvedNormalVariance;
        resolvedCavityAmbientOcclusion = matterShading.cavityAmbientOcclusion;
        resolvedDirectHeightMicroShadow = matterShading.directHeightMicroShadow;
        resolvedSnowCrystalSparkle = matterShading.snowCrystalSparkle;
        resolvedVegetationVelvetWeight = matterShading.vegetationVelvetWeight;
#ifndef DERIVEAN_TERRAIN_FAST_FROXEL_ONLY
    }

    if (magmaCrustUniforms.stateParameters.x > 0.5 && moltenPlateWeight > 1.0e-3) {
        const float horizontalFootprintMeters =
            max(max(length(materialDerivativeX.xz), length(materialDerivativeY.xz)), 1.0e-3);
        const UnifiedArchetypeMagmaSurfaceResult magmaSurface = evaluateUnifiedArchetypeMagmaShading(
            magmaCrustUniforms, moltenPlateWeight, input.opticalStrataAndTemperature.w, chartPositionMeters,
            uniforms.chartEastWorldAndReserved.xyz, uniforms.chartUpWorldAndReserved.xyz,
            uniforms.chartSouthWorldAndReserved.xyz, surfaceNormal, radialUp, viewDirectionUnit,
            horizontalFootprintMeters);
        if (pureMoltenCrustPixel) {
            resolvedAlbedoRgb = magmaSurface.linearAlbedoRgb;
            resolvedOpticalChannels = float4(magmaSurface.roughness, 0.0, 1.0, 0.0);
            resolvedShadingNormalUnit = magmaSurface.shadingNormalUnit;
            resolvedUnresolvedNormalVariance = 0.0;
            resolvedCavityAmbientOcclusion = 1.0;
            resolvedDirectHeightMicroShadow = 1.0;
            resolvedEmissionTemperatureKelvin = magmaSurface.emissionTemperatureKelvin;
            riftRimBounceRadianceRgb = magmaSurface.riftRimBounceRadianceRgb;
        } else if (magmaSurface.activeBlendWeight > 1.0e-3) {
            resolvedAlbedoRgb = lerp(resolvedAlbedoRgb, magmaSurface.linearAlbedoRgb, magmaSurface.activeBlendWeight);
            resolvedOpticalChannels.x =
                lerp(resolvedOpticalChannels.x, magmaSurface.roughness, magmaSurface.activeBlendWeight);
            resolvedOpticalChannels.y = lerp(resolvedOpticalChannels.y, 0.0, magmaSurface.activeBlendWeight);
            resolvedShadingNormalUnit = normalize(
                lerp(resolvedShadingNormalUnit, magmaSurface.shadingNormalUnit, magmaSurface.activeBlendWeight));
            resolvedUnresolvedNormalVariance =
                lerp(resolvedUnresolvedNormalVariance, 0.0, magmaSurface.activeBlendWeight);
            resolvedCavityAmbientOcclusion = lerp(resolvedCavityAmbientOcclusion, 1.0, magmaSurface.activeBlendWeight);
            resolvedDirectHeightMicroShadow =
                lerp(resolvedDirectHeightMicroShadow, 1.0, magmaSurface.activeBlendWeight);
            resolvedEmissionTemperatureKelvin = lerp(
                resolvedEmissionTemperatureKelvin, magmaSurface.emissionTemperatureKelvin, magmaSurface.activeBlendWeight);
            riftRimBounceRadianceRgb = magmaSurface.riftRimBounceRadianceRgb * magmaSurface.activeBlendWeight;
        }
    }
#endif

    const float bakedVolumetricOcclusion = saturate(input.linearAlbedoAndBakedOcclusion.w);
    const float combinedIndirectOcclusion =
        saturate(resolvedCavityAmbientOcclusion * min(bakedVolumetricOcclusion, screenSpaceOcclusion));

    float3 reflectedRadiance = evaluateDielectricSolidSurfaceRadiance(
        resolvedAlbedoRgb, resolvedShadingNormalUnit, surfaceNormal, viewDirectionUnit,
        resolvedOpticalChannels, resolvedUnresolvedNormalVariance, resolvedSnowCrystalSparkle,
        diffuseSkyAndBounceIrradiance, sunDirection, directSolarIrradianceOverPi, moonDirectionUnit,
        directMoonIrradianceOverPi, flashlightSample, resolvedCavityAmbientOcclusion, combinedIndirectOcclusion,
        resolvedDirectHeightMicroShadow, true, resolvedVegetationVelvetWeight);
    reflectedRadiance += riftRimBounceRadianceRgb * combinedIndirectOcclusion;

#ifdef DERIVEAN_TERRAIN_FAST_FROXEL_ONLY
    const float3 emissionRadiance =
        resolveSurfaceEmissionRadiance(resolvedEmissionTemperatureKelvin, uniforms.ambientMoltenSkinParameters);
    float3 surfaceRadiance = reflectedRadiance + emissionRadiance;
    if (atmospherePressureScale > 0.0 && eyeDistanceMeters > 1.0e-3) {
        float3 airTransmittance = float3(1.0, 1.0, 1.0);
        float3 airInscatter = float3(0.0, 0.0, 0.0);
        sampleAerialPerspectiveFroxelVolume(
            aerialPerspectiveInscatterTexture, aerialPerspectiveOpticalDepthTexture, atmosphereLookupUniforms,
            input.clipPosition.xy, eyeDistanceMeters, airTransmittance, airInscatter);
        composeLocalValleyHeightHaze(
            surfacePointMeters, input.surfaceOffsetFromEyeMeters, uniforms.localObserverAndSolarRadiusRadians.xyz,
            uniforms.localSunAndCellsPerSide.xyz, uniforms.solarIrradianceAndLightingOptions.x, planetRadiusMeters,
            atmospherePressureScale, uniforms.atmosphericOptics, uniforms.surfaceWeatheringAndValleyHazeParameters,
            airTransmittance, airInscatter, eyeDistanceMeters, surfaceRadiusMeters, radialUp,
            uniforms.flashlightConeAndReferenceDistance.w, atmosphereLookupUniforms.normalizedAfterglowAndReserved.w);
        surfaceRadiance = surfaceRadiance * airTransmittance + airInscatter;
    }
    const float cameraExposure = uniforms.cameraExposureScale > 0.0 ? uniforms.cameraExposureScale : 0.94;
    if (uniforms.linearHdrOutput > 0.5) {
        const float3 exposedRadiance = max(surfaceRadiance * cameraExposure, float3(0.0, 0.0, 0.0));
        return float4(min(exposedRadiance, float3(65000.0, 65000.0, 65000.0)), 1.0);
    }
    const float3 displayLinear = applyAgxToneMapping(surfaceRadiance, cameraExposure);
    return float4(encodeLinearToSrgb(displayLinear), 1.0);
#else
    return finalizeSurfaceFragmentDisplayOutput(
        volumetricCloudShapeTexture, volumetricCloudDetailTexture, aerialPerspectiveInscatterTexture,
        aerialPerspectiveOpticalDepthTexture, atmosphereLookupUniforms, uniforms, reflectedRadiance,
        resolvedEmissionTemperatureKelvin, surfacePointMeters, input.surfaceOffsetFromEyeMeters,
        input.clipPosition.xy, planetRadiusMeters, atmospherePressureScale);
#endif
}
