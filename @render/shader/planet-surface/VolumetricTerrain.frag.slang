#include "planet-surface/SurfaceDielectricShading.slang"
#include "planet-surface/SurfaceFlashlight.slang"
#include "planet-surface/SurfaceFragmentLightingCommon.slang"
#include "planet-surface/SurfaceFragmentUniformBindings.slang"
#include "planet-surface/SurfaceVolumetricMatterShading.slang"
#include "three-band-terrain/UnifiedArchetypeMagmaShading.slang"

[[vk::binding(3, 2)]] Sampler3D volumetricCloudShapeTexture : register(t3, space2) : register(s3, space2);
[[vk::binding(4, 2)]] Sampler3D volumetricCloudDetailTexture : register(t4, space2) : register(s4, space2);
[[vk::binding(5, 2)]] Sampler3D aerialPerspectiveInscatterTexture : register(t5, space2) : register(s5, space2);
[[vk::binding(6, 2)]] Sampler3D aerialPerspectiveOpticalDepthTexture : register(t6, space2) : register(s6, space2);
[[vk::binding(7, 2)]] Sampler2D atmosphereDirectTransmittanceTexture : register(t7, space2) : register(s7, space2);
[[vk::binding(8, 2)]] Sampler2DArray cascadeShadowDepthArray : register(t8, space2) : register(s8, space2);
[[vk::binding(9, 2)]] Sampler2D screenSpaceAmbientOcclusionTexture : register(t9, space2) : register(s9, space2);

// True 3D volumetric terrain dielectric shading: combines 4-cascade directional shadows (4.8 km) with far-field
// clipmap horizon shadows, baked 3D volumetric hemisphere AO + half-res compute GTAO + micro-cavity Jimenez
// multi-bounce GI, Sun/Moon/flashlight direct lighting, Planck thermal emission, froxel aerial perspective
// (Hillaire 2020), and AgX/HDR output.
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

    const float3 radialUp = normalize(input.planetCenteredPosition);
    const float3 surfaceNormal = normalize(input.worldCurvedNormal);
    const float planetRadiusMeters = max(uniforms.eyeMetersAndRadius.w, 1.0);
    const float3 surfacePointMeters = input.planetCenteredPosition * planetRadiusMeters;
    const float2 chartPositionMeters = input.materialCoordinatesMeters.xz;
    const float surfaceElevationMeters = input.materialCoordinatesMeters.y;
    const float eyeDistanceMeters = length(input.surfaceOffsetFromEyeMeters);
    const float3 viewDirectionUnit = -input.surfaceOffsetFromEyeMeters / max(eyeDistanceMeters, 1.0e-5);

    const float clipmapOuterFadeWeight = computeClipmapOuterFadeWeight(uniforms.surfaceClipmap, chartPositionMeters);
    const int baseClipmapRingIndex =
        clipmapOuterFadeWeight > 0.0 ? resolveBaseClipmapRing(uniforms.surfaceClipmap, chartPositionMeters) : 4;
    const float horizonShadowStartDistanceMeters = cascadeShadowUniforms.activeAndBlendParameters.x > 0.5 ? 24.0 : 0.0;

    const SurfaceSolarEclipseContext solarContext =
        evaluateSurfaceSolarEclipseContext(uniforms, input.planetCenteredPosition, radialUp);
    const float3 sunDirection = solarContext.sunDirectionUnit;
    const float horizonFraction = solarContext.horizonFraction;
    const float solarEclipseVisibility = solarContext.solarEclipseVisibility;

    const float rawSolarFacing = dot(surfaceNormal, sunDirection);
    const float atmospherePressureScale = uniforms.solarIrradianceAndLightingOptions.z;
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

    float terrainSkyVisibility = 1.0;
    float3 unifiedBounceIrradiance = float3(0.0, 0.0, 0.0);
    samplePreintegratedTerrainOcclusionAndBounce(
        uniforms.surfaceClipmap, chartPositionMeters, radialUp, surfaceNormal, clipmapOuterFadeWeight,
        baseClipmapRingIndex, terrainSkyVisibility, unifiedBounceIrradiance);

    const float upwardFacing = 0.5 + 0.5 * dot(surfaceNormal, radialUp);
    const float effectiveAmbientOcclusion = lerp(0.18, 1.0, terrainSkyVisibility);
    const float solarElevationFactor = smoothstep(-0.14, 0.22, dot(radialUp, sunDirection)) * solarEclipseVisibility;
    const float atmosphericPresence = smoothstep(0.0, 0.25, atmospherePressureScale);
    const float baseAmbientIrradiance = (0.020 + 0.016 * upwardFacing) * effectiveAmbientOcclusion *
        lerp(1.0, 0.22, atmosphericPresence * solarElevationFactor);
    const float daylightSkyDomeIrradiance =
        0.020 * (1.0 - atmosphericPresence) * horizonFraction * uniforms.solarIrradianceAndLightingOptions.x *
        effectiveAmbientOcclusion;
    const float horizonSkyVisibility = terrainSkyVisibility * terrainSkyVisibility;
    float3 directSunTransmittance = float3(1.0, 1.0, 1.0);
    float3 atmosphericSkyDomeBoost = float3(0.0, 0.0, 0.0);
    evaluateSurfaceAtmosphericDirectAndSkyIrradianceWithLookup(
        atmosphereDirectTransmittanceTexture, atmosphereLookupUniforms, surfacePointMeters, surfaceNormal,
        sunDirection, planetRadiusMeters, uniforms.solarIrradianceAndLightingOptions.w, atmospherePressureScale,
        uniforms.localObserverAndSolarRadiusRadians.w, uniforms.solarIrradianceAndLightingOptions.x,
        solarElevationFactor, horizonSkyVisibility, effectiveAmbientOcclusion, uniforms.atmosphericOptics,
        directSunTransmittance, atmosphericSkyDomeBoost);
    const float3 diffuseSkyAndBounceIrradiance =
        float3(baseAmbientIrradiance + daylightSkyDomeIrradiance) + atmosphericSkyDomeBoost + unifiedBounceIrradiance;
    const float3 directSolarIrradianceOverPi = directSunTransmittance *
        (referenceSolarIrradianceOverPi * directSolarVisibility * uniforms.solarIrradianceAndLightingOptions.x);

    const SurfaceFlashlightLightSample flashlightSample = evaluateSurfaceFlashlightLightSample(
        input.surfaceOffsetFromEyeMeters, uniforms.flashlightOriginOffsetAndRangeMeters,
        uniforms.flashlightDirectionAndPower, uniforms.flashlightConeAndReferenceDistance);

    const float screenSpaceOcclusion = sampleScreenSpaceAmbientOcclusion(
        screenSpaceAmbientOcclusionTexture, cascadeShadowUniforms, input.clipPosition.xy);
    const VolumetricMatterShadingResult matterShading = evaluateVolumetricMatterShading(
        input, surfaceNormal, radialUp, viewDirectionUnit, sunDirection, eyeDistanceMeters, screenSpaceOcclusion,
        materialDerivativeX, materialDerivativeY, worldPositionDerivativeX, worldPositionDerivativeY,
        worldNormalDerivativeX, worldNormalDerivativeY, stratigraphicOffsetDerivativeX,
        stratigraphicOffsetDerivativeY, uniforms.surfaceGrid, uniforms.surfaceWeatheringAndValleyHazeParameters);

    float3 resolvedAlbedoRgb = matterShading.albedoRgb;
    float3 resolvedShadingNormalUnit = matterShading.perturbedNormalUnit;
    float4 resolvedOpticalChannels = matterShading.resolvedOpticalChannels;
    float resolvedUnresolvedNormalVariance = matterShading.unresolvedNormalVariance;
    float resolvedCavityAmbientOcclusion = matterShading.cavityAmbientOcclusion;
    float resolvedDirectHeightMicroShadow = matterShading.directHeightMicroShadow;
    float resolvedEmissionTemperatureKelvin = input.opticalStrataAndTemperature.w;
    float3 riftRimBounceRadianceRgb = float3(0.0, 0.0, 0.0);

    const float moltenPlateWeight = saturate(input.moltenCrustParameters.x);
    if (magmaCrustUniforms.stateParameters.x > 0.5 && moltenPlateWeight > 1.0e-3) {
        const float horizontalFootprintMeters =
            max(max(length(materialDerivativeX.xz), length(materialDerivativeY.xz)), 1.0e-3);
        const UnifiedArchetypeMagmaSurfaceResult magmaSurface = evaluateUnifiedArchetypeMagmaShading(
            magmaCrustUniforms, moltenPlateWeight, input.opticalStrataAndTemperature.w, chartPositionMeters,
            uniforms.chartEastWorldAndReserved.xyz, uniforms.chartUpWorldAndReserved.xyz,
            uniforms.chartSouthWorldAndReserved.xyz, surfaceNormal, radialUp, viewDirectionUnit,
            horizontalFootprintMeters);
        if (magmaSurface.activeBlendWeight > 1.0e-3) {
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

    const float bakedVolumetricOcclusion = saturate(input.linearAlbedoAndBakedOcclusion.w);
    const float combinedIndirectOcclusion =
        saturate(resolvedCavityAmbientOcclusion * min(bakedVolumetricOcclusion, screenSpaceOcclusion));

    float3 reflectedRadiance = evaluateDielectricSolidSurfaceRadiance(
        resolvedAlbedoRgb, resolvedShadingNormalUnit, surfaceNormal, viewDirectionUnit,
        resolvedOpticalChannels, resolvedUnresolvedNormalVariance, matterShading.snowCrystalSparkle,
        diffuseSkyAndBounceIrradiance, sunDirection, directSolarIrradianceOverPi, moonDirectionUnit,
        directMoonIrradianceOverPi, flashlightSample, resolvedCavityAmbientOcclusion, combinedIndirectOcclusion,
        resolvedDirectHeightMicroShadow, true, matterShading.vegetationVelvetWeight);
    reflectedRadiance += riftRimBounceRadianceRgb * combinedIndirectOcclusion;

    return finalizeSurfaceFragmentDisplayOutput(
        volumetricCloudShapeTexture, volumetricCloudDetailTexture, aerialPerspectiveInscatterTexture,
        aerialPerspectiveOpticalDepthTexture, atmosphereLookupUniforms, uniforms, reflectedRadiance,
        resolvedEmissionTemperatureKelvin, surfacePointMeters, input.surfaceOffsetFromEyeMeters,
        input.clipPosition.xy, planetRadiusMeters, atmospherePressureScale);
}
