#include "planet-surface/AtmosphereLookupUniforms.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceBakedDetailSampling.slang"
#include "planet-surface/SurfaceFarFieldWaterWave.slang"
#include "planet-surface/SurfaceFlashlight.slang"
#include "planet-surface/SurfaceFragmentLightingCommon.slang"
#include "planet-surface/SurfaceSolidTerrainComposition.slang"
#include "world/SurfaceWaterOptics.slang"
#include "world/VolumetricCloudShell.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space3);
ConstantBuffer<AtmosphereLookupSamplingUniforms> atmosphereLookupUniforms : register(b1, space3);
ConstantBuffer<MagmaCrustShaderUniforms> magmaCrustUniforms : register(b2, space3);
ConstantBuffer<CascadeShadowShaderUniforms> cascadeShadowUniforms : register(b3, space3);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
ConstantBuffer<AtmosphereLookupSamplingUniforms> atmosphereLookupUniforms;
ConstantBuffer<MagmaCrustShaderUniforms> magmaCrustUniforms;
ConstantBuffer<CascadeShadowShaderUniforms> cascadeShadowUniforms;
#endif

[[vk::binding(3, 2)]] Sampler3D volumetricCloudShapeTexture : register(t3, space2) : register(s3, space2);
[[vk::binding(4, 2)]] Sampler3D volumetricCloudDetailTexture : register(t4, space2) : register(s4, space2);
[[vk::binding(5, 2)]] Sampler2D oceanWaveSwellFieldTexture : register(t5, space2) : register(s5, space2);
[[vk::binding(6, 2)]] Sampler2D oceanWaveChopFieldTexture : register(t6, space2) : register(s6, space2);
[[vk::binding(7, 2)]] Sampler3D aerialPerspectiveInscatterTexture : register(t7, space2) : register(s7, space2);
[[vk::binding(8, 2)]] Sampler3D aerialPerspectiveOpticalDepthTexture : register(t8, space2) : register(s8, space2);
[[vk::binding(9, 2)]] Sampler2D atmosphereDirectTransmittanceTexture : register(t9, space2) : register(s9, space2);
[[vk::binding(10, 2)]] Sampler2DArray surfaceDetailNormalHeightCavityArray : register(t10, space2) : register(s10, space2);
[[vk::binding(11, 2)]] Sampler2DArray surfaceDetailMaterialArray : register(t11, space2) : register(s11, space2);
[[vk::binding(12, 2)]] Sampler2DArray cascadeShadowDepthArray : register(t12, space2) : register(s12, space2);
[[vk::binding(13, 2)]] Sampler2D screenSpaceAmbientOcclusionTexture : register(t13, space2) : register(s13, space2);

// Dielectric GGX microfacet PBR physical layered solid terrain + dielectric water Fresnel/Cox-Munk with heightfield
// horizon shadows (Max 1988), Moonlight (Russell 1916; Kieffer & Stone 2005), Jimenez multi-bounce AO, Lagarde specular
// occlusion, Chan micro-shadowing, Planck blackbody emission, froxel aerial perspective (Hillaire 2020), and AgX.
[shader("fragment")]
float4 fragmentMain(PlanetSurfaceVertexOutput input) : SV_Target {
    const float3 radialUp = normalize(input.planetCenteredPosition);
    const float3 surfaceNormal = normalize(input.radialNormal);
    const float planetRadiusMeters = uniforms.eyeMetersAndRadius.w;
    const float3 surfacePointMeters = input.planetCenteredPosition * planetRadiusMeters;
    const float2 chartPositionMeters = input.materialCoordinatesMeters.xz;
    const float horizontalSign = dot(surfaceNormal, radialUp) >= 0.0 ? 1.0 : -1.0;
    const float surfaceElevationMeters = input.materialCoordinatesMeters.y + horizontalSign * (0.5 / float(uniforms.surfaceGrid.z));
    const bool layeredSurfaceEnabled = input.chunkLayerRegimesAndIce.w > 0.5;

    // Keep EVERY screen-space derivative in strictly uniform control flow before any branch or shadow gating.
    const float3 materialDerivativeX = ddx(input.materialCoordinatesMeters);
    const float3 materialDerivativeY = ddy(input.materialCoordinatesMeters);
    const float3 positionDerivativeX = ddx(input.surfaceOffsetFromEyeMeters);
    const float3 positionDerivativeY = ddy(input.surfaceOffsetFromEyeMeters);
    const float horizontalFootprintMeters = max(length(materialDerivativeX), length(materialDerivativeY));
    const float verticalFootprintMeters = max(abs(ddx(surfaceElevationMeters)), abs(ddy(surfaceElevationMeters)));
    const float4 soilAndSnowCoverDerivatives = float4(
        ddx(input.surfaceLayerCoverAndCurvature.x), ddy(input.surfaceLayerCoverAndCurvature.x),
        ddx(input.surfaceOpticalChannels.w), ddy(input.surfaceOpticalChannels.w));

    const float roofOcclusion = saturate(input.matteAlbedoAndOcclusion.w);
    const float waterWeight = saturate(input.liquidWaterAndGrainScale.x) * smoothstep(0.75, 0.92, dot(surfaceNormal, radialUp));
    const float mineralGrainScale = saturate(input.liquidWaterAndGrainScale.y);
    const float eyeDistanceMeters = length(input.surfaceOffsetFromEyeMeters);
    const float3 viewDirectionUnit = -input.surfaceOffsetFromEyeMeters / max(eyeDistanceMeters, 1.0e-5);
    const float solidRockCreaseExposure =
        saturate(input.surfaceOpticalChannels.z) * (1.0 - saturate(input.surfaceOpticalChannels.w)) * (1.0 - waterWeight);
    const float3 solidMacroNormal = resolveEdgePreservingRockMacroNormal(
        surfaceNormal, positionDerivativeX, positionDerivativeY, eyeDistanceMeters, solidRockCreaseExposure,
        layeredSurfaceEnabled);

    const float clipmapOuterFadeWeight = computeClipmapOuterFadeWeight(uniforms.surfaceClipmap, chartPositionMeters);
    const int baseClipmapRingIndex =
        clipmapOuterFadeWeight > 0.0 ? resolveBaseClipmapRing(uniforms.surfaceClipmap, chartPositionMeters) : 4;

    const SurfaceSolarEclipseContext solarContext =
        evaluateSurfaceSolarEclipseContext(uniforms, input.planetCenteredPosition, radialUp);
    const float3 sunDirection = solarContext.sunDirectionUnit;
    const float horizonFraction = solarContext.horizonFraction;
    const float solarEclipseVisibility = solarContext.solarEclipseVisibility;
    const float rawSolarFacing = dot(solidMacroNormal, sunDirection);
    const float3 voxelCoordinates = input.materialCoordinatesMeters * float(uniforms.surfaceGrid.z);
    const float atmospherePressureScale = uniforms.solarIrradianceAndLightingOptions.z;
    const float roofOcclusionFactor = 1.0 - 0.86 * roofOcclusion;
    float directSolarVisibility = horizonFraction * solarEclipseVisibility * roofOcclusionFactor;
    const float shadowOriginElevationMeters = resolveSurfaceShadowOriginElevationMeters(
        uniforms.surfaceClipmap, chartPositionMeters, surfaceElevationMeters, waterWeight, input.surfaceOpticalChannels, baseClipmapRingIndex);
    if (directSolarVisibility > 0.0 && (rawSolarFacing > -0.06 || waterWeight > 0.0)) {
        directSolarVisibility *= evaluateSurfaceDirectionalShadowVisibility(
            cascadeShadowDepthArray, cascadeShadowUniforms, uniforms, chartPositionMeters, shadowOriginElevationMeters,
            surfaceElevationMeters, radialUp, input.surfaceOffsetFromEyeMeters, solidMacroNormal, sunDirection,
            input.clipPosition.xy, planetRadiusMeters, uniforms.localObserverAndSolarRadiusRadians.w,
            clipmapOuterFadeWeight, baseClipmapRingIndex, 0.0, 1.0, atmospherePressureScale);
    }
    const float sunlight = directSolarVisibility * saturate(rawSolarFacing);

    // Physical direct Moonlight (strictly matte Lambertian on rock/ice; lunar glitter on liquid water).
    const float3 directLunarLightTint = evaluateSurfaceLunarLightTintRgb(
        uniforms.cascadeAnchorSurfacePointAndReserved.w, atmospherePressureScale);
    float3 moonDirectionUnit = float3(0.0, 1.0, 0.0), directMoonTransmittance = float3(-1.0, -1.0, -1.0);
    const float lunarIrradianceScale = uniforms.localMoonDirectionAndIrradianceScale.w;
    const float3 directMoonIrradianceOverPi = evaluateSurfaceDirectMoonLighting(
        atmosphereDirectTransmittanceTexture, atmosphereLookupUniforms, cascadeShadowDepthArray, cascadeShadowUniforms,
        uniforms, surfacePointMeters, chartPositionMeters, shadowOriginElevationMeters, surfaceElevationMeters, radialUp,
        input.surfaceOffsetFromEyeMeters, solidMacroNormal, input.clipPosition.xy, planetRadiusMeters,
        clipmapOuterFadeWeight, baseClipmapRingIndex, 0.0, atmospherePressureScale, roofOcclusionFactor, waterWeight,
        sunlight, directLunarLightTint, moonDirectionUnit, directMoonTransmittance);

    float terrainSkyVisibility = 1.0;
    float3 unifiedBounceIrradiance = float3(0.0, 0.0, 0.0);
    samplePreintegratedTerrainOcclusionAndBounce(uniforms.surfaceClipmap, chartPositionMeters, radialUp, solidMacroNormal,
        clipmapOuterFadeWeight, baseClipmapRingIndex, terrainSkyVisibility, unifiedBounceIrradiance);

    const float upwardFacing = 0.5 + 0.5 * dot(solidMacroNormal, radialUp);
    const float effectiveAmbientOcclusion = lerp(0.18, 1.0, terrainSkyVisibility);
    const float solarElevationFactor = smoothstep(-0.14, 0.22, dot(radialUp, sunDirection)) * solarEclipseVisibility;
    const float atmosphericPresence = smoothstep(0.0, 0.25, atmospherePressureScale);
    const float baseAmbientIrradiance = (0.020 + 0.016 * upwardFacing) * effectiveAmbientOcclusion *
        (1.0 - 0.35 * roofOcclusion) * lerp(1.0, 0.22, atmosphericPresence * solarElevationFactor);
    const float skyDomeOcclusionFactor = effectiveAmbientOcclusion * (1.0 - 0.50 * roofOcclusion);
    const float daylightSkyDomeIrradiance =
        0.020 * (1.0 - atmosphericPresence) * horizonFraction * uniforms.solarIrradianceAndLightingOptions.x * skyDomeOcclusionFactor;
    const float horizonSkyVisibility = terrainSkyVisibility * terrainSkyVisibility * (1.0 - 0.80 * roofOcclusion);
    float3 directSunTransmittance = float3(1.0, 1.0, 1.0), atmosphericSkyDomeBoost = float3(0.0, 0.0, 0.0);
    evaluateSurfaceAtmosphericDirectAndSkyIrradianceWithLookup(
        atmosphereDirectTransmittanceTexture, atmosphereLookupUniforms, surfacePointMeters, solidMacroNormal,
        sunDirection, planetRadiusMeters, uniforms.solarIrradianceAndLightingOptions.w, atmospherePressureScale,
        uniforms.localObserverAndSolarRadiusRadians.w, uniforms.solarIrradianceAndLightingOptions.x,
        solarElevationFactor, horizonSkyVisibility, skyDomeOcclusionFactor, uniforms.atmosphericOptics,
        directSunTransmittance, atmosphericSkyDomeBoost);
    const float3 diffuseSkyAndBounceIrradiance =
        float3(baseAmbientIrradiance + daylightSkyDomeIrradiance) + atmosphericSkyDomeBoost + unifiedBounceIrradiance;
    const float3 directSolarIrradianceOverPi = directSunTransmittance *
        (referenceSolarIrradianceOverPi * directSolarVisibility * uniforms.solarIrradianceAndLightingOptions.x);
    const SurfaceFlashlightLightSample flashlightSample = evaluateSurfaceFlashlightLightSample(
        input.surfaceOffsetFromEyeMeters, uniforms.flashlightOriginOffsetAndRangeMeters,
        uniforms.flashlightDirectionAndPower, uniforms.flashlightConeAndReferenceDistance);

    const float3 baseSurfaceAlbedo = max(input.matteAlbedoAndOcclusion.xyz, float3(0.0));
    const float rawScreenSpaceOcclusion = sampleScreenSpaceAmbientOcclusion(
        screenSpaceAmbientOcclusionTexture, cascadeShadowUniforms, input.clipPosition.xy);
    const float solidScreenSpaceOcclusion = lerp(rawScreenSpaceOcclusion, 1.0, waterWeight);
    float resolvedEmissionTemperatureKelvin = input.surfaceThermalAndMeltCrust.w;
    float3 reflectedRadiance = evaluateSolidTerrainReflectedRadiance(
        magmaCrustUniforms, surfaceDetailNormalHeightCavityArray, surfaceDetailMaterialArray, input,
        uniforms.surfaceGrid.xy, uniforms.surfaceGrid.z, chartPositionMeters, surfaceElevationMeters,
        shadowOriginElevationMeters, voxelCoordinates, materialDerivativeX, materialDerivativeY, positionDerivativeX,
        positionDerivativeY, soilAndSnowCoverDerivatives, horizontalFootprintMeters, verticalFootprintMeters,
        solidMacroNormal, radialUp, viewDirectionUnit, sunDirection, directSolarIrradianceOverPi, moonDirectionUnit,
        directMoonIrradianceOverPi, diffuseSkyAndBounceIrradiance, flashlightSample,
        uniforms.chartEastWorldAndReserved.xyz, uniforms.chartUpWorldAndReserved.xyz,
        uniforms.chartSouthWorldAndReserved.xyz, baseSurfaceAlbedo, mineralGrainScale, waterWeight, eyeDistanceMeters,
        roofOcclusion, solidScreenSpaceOcclusion, layeredSurfaceEnabled, resolvedEmissionTemperatureKelvin);
    if (waterWeight > 0.0) {
        const float3 waterChartPointMeters = input.surfaceOffsetFromEyeMeters + uniforms.eyeMetersAndRadius.xyz;
        float2 unusedDominantWindChartUnit = float2(1.0, 0.0);
        const float baseLocalWaveExposure = smoothstep(0.02, 0.25, uniforms.oceanWaveField.elapsedSecondsWaveHeightIceDampingAndActive.y);
        const float farFieldWaveExposure = resolveClipmapShelteredWaterWaveExposure(
            uniforms, waterChartPointMeters, chartPositionMeters, surfaceElevationMeters, planetRadiusMeters,
            baseLocalWaveExposure, unusedDominantWindChartUnit, true);
        float unresolvedWaveSlopeVariance = 0.0015;
        const float3 waterNormal = evaluateOceanWaveSurfaceNormalAndVariance(
            oceanWaveSwellFieldTexture, oceanWaveChopFieldTexture, uniforms.oceanWaveField, surfaceNormal, radialUp,
            viewDirectionUnit, waterChartPointMeters, eyeDistanceMeters, planetRadiusMeters,
            uniforms.chartEastWorldAndReserved.xyz, uniforms.chartUpWorldAndReserved.xyz,
            uniforms.chartSouthWorldAndReserved.xyz, unresolvedWaveSlopeVariance, farFieldWaveExposure);
        const float windCapillaryDrive = farFieldWaveExposure * smoothstep(0.0, 0.15, atmospherePressureScale) * baseLocalWaveExposure;
        unresolvedWaveSlopeVariance += 0.002116 * windCapillaryDrive * windCapillaryDrive;
        const float waterEffectiveRoughness = evaluateToksvigWaterRoughness(liquidWaterMicroRoughness, unresolvedWaveSlopeVariance);
        WaterEnvironmentDome waterEnvironmentDome;
        waterEnvironmentDome.skyDomeReflectionRadianceRgb = evaluateWaterReflectedSkyRadiance(
            surfacePointMeters, waterNormal, radialUp, viewDirectionUnit, sunDirection,
            uniforms.solarIrradianceAndLightingOptions.x, solarEclipseVisibility, horizonFraction, directSunTransmittance,
            uniforms.localMoonDirectionAndIrradianceScale.xyz, lunarIrradianceScale, directLunarLightTint, planetRadiusMeters,
            uniforms.solarIrradianceAndLightingOptions.w, atmospherePressureScale, skyDomeOcclusionFactor,
            uniforms.atmosphericOptics, directMoonTransmittance);
        waterEnvironmentDome.skyDomeDiffuseIrradianceRgb = diffuseSkyAndBounceIrradiance;
        waterEnvironmentDome.emissiveSkyPhenomenaRadianceRgb = float3(0.0, 0.0, 0.0);
        WaterSurfaceLightAccumulator waterLights = makeEmptyWaterSurfaceLightAccumulator();
        accumulateWaterDirectionalLight(waterLights, makeWaterDirectionalLight(sunDirection, directSolarIrradianceOverPi, 0.0),
            waterNormal, viewDirectionUnit, waterEffectiveRoughness);
        accumulateWaterDirectionalLight(waterLights, makeWaterDirectionalLight(moonDirectionUnit, directMoonIrradianceOverPi, 0.0),
            waterNormal, viewDirectionUnit, waterEffectiveRoughness);
        if (flashlightSample.valid > 0.0) {
            accumulateWaterDirectionalLight(waterLights, makeWaterDirectionalLight(
                flashlightSample.directionToLightUnit, flashlightSample.incidentIrradianceRgb, 0.06),
                waterNormal, viewDirectionUnit, waterEffectiveRoughness);
        }
        reflectedRadiance = lerp(reflectedRadiance, evaluateWaterSurfaceRadiance(
            baseSurfaceAlbedo, waterNormal, viewDirectionUnit, waterEffectiveRoughness, waterEnvironmentDome, waterLights), waterWeight);
    }
    return finalizeSurfaceFragmentDisplayOutput(
        volumetricCloudShapeTexture, volumetricCloudDetailTexture, aerialPerspectiveInscatterTexture,
        aerialPerspectiveOpticalDepthTexture, atmosphereLookupUniforms, uniforms, reflectedRadiance,
        resolvedEmissionTemperatureKelvin, surfacePointMeters, input.surfaceOffsetFromEyeMeters, input.clipPosition.xy,
        planetRadiusMeters, atmospherePressureScale);
}
