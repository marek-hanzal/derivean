#include "planet-surface/AtmosphereLookupUniforms.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceBakedDetailSampling.slang"
#include "planet-surface/SurfaceCloudAerialPerspective.slang"
#include "planet-surface/SurfaceDielectricShading.slang"
#include "planet-surface/SurfaceFarFieldWaterWave.slang"
#include "planet-surface/SurfaceFlashlight.slang"
#include "planet-surface/SurfaceMaterialGrain.slang"
#include "planet-surface/SurfacePhysicalLayerStack.slang"
#include "planet-surface/SurfaceShadingEpilogue.slang"
#include "world/SurfaceWaterOptics.slang"
#include "world/VolumetricCloudShell.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space3);
ConstantBuffer<AtmosphereLookupSamplingUniforms> atmosphereLookupUniforms : register(b1, space3);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
ConstantBuffer<AtmosphereLookupSamplingUniforms> atmosphereLookupUniforms;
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
    const bool isRockFormationSurface = (uniforms.surfaceGrid.w & 0x20u) != 0u;
    const float horizontalSign = isRockFormationSurface ? 0.0 : (dot(surfaceNormal, radialUp) >= 0.0 ? 1.0 : -1.0);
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
        surfaceNormal, input.surfaceOffsetFromEyeMeters, solidRockCreaseExposure, layeredSurfaceEnabled);

    const float clipmapOuterFadeWeight = computeClipmapOuterFadeWeight(uniforms.surfaceClipmap, chartPositionMeters);
    const int baseClipmapRingIndex =
        clipmapOuterFadeWeight > 0.0 ? resolveBaseClipmapRing(uniforms.surfaceClipmap, chartPositionMeters) : 4;

    const bool hasSolarDisc = uniforms.localEclipseGeometry.sunCenterAndRadius.w > 0.0;
    const float3 toSun = uniforms.localEclipseGeometry.sunCenterAndRadius.xyz - input.planetCenteredPosition;
    const float3 sunDirection = hasSolarDisc ? normalize(toSun) : uniforms.localSunAndCellsPerSide.xyz;
    const float horizonFraction = hasSolarDisc
        ? evaluateSolarDiscHorizonFraction(toSun, uniforms.localEclipseGeometry.sunCenterAndRadius.w, radialUp)
        : (dot(radialUp, sunDirection) > 0.0 ? 1.0 : 0.0);
    const float solarEclipseVisibility = (horizonFraction > 0.0 && uniforms.regionalGeometry.y != 0u)
        ? evaluatePlanetSolarVisibility(input.planetCenteredPosition, radialUp, uniforms.localEclipseGeometry) : 1.0;
    const float rawSolarFacing = dot(solidMacroNormal, sunDirection);
    const float3 voxelCoordinates = input.materialCoordinatesMeters * float(uniforms.surfaceGrid.z);
    const float atmospherePressureScale = uniforms.solarIrradianceAndLightingOptions.z;
    float directSolarVisibility = horizonFraction * solarEclipseVisibility * (1.0 - 0.86 * roofOcclusion);
    const float shadowOriginElevationMeters = resolveSurfaceShadowOriginElevationMeters(
        uniforms.surfaceClipmap, chartPositionMeters, surfaceElevationMeters, waterWeight, input.surfaceOpticalChannels, baseClipmapRingIndex);
    const HorizonShadowStartParameters horizonShadowStart = resolveHorizonShadowStartParameters(
        isRockFormationSurface, chartPositionMeters, shadowOriginElevationMeters, radialUp, solidMacroNormal);
    if (directSolarVisibility > 0.0 && (rawSolarFacing > -0.06 || waterWeight > 0.0)) {
        directSolarVisibility *= evaluateSurfaceHorizonShadow(
            uniforms.surfaceClipmap, horizonShadowStart.chartMeters, horizonShadowStart.elevationMeters, radialUp,
            sunDirection, planetRadiusMeters, uniforms.localObserverAndSolarRadiusRadians.w, clipmapOuterFadeWeight,
            baseClipmapRingIndex, 12, horizonShadowStart.minimumStartDistanceMeters);
        if (atmospherePressureScale > 0.0) {
            directSolarVisibility *= evaluateSurfaceChartCloudShadow(
                radialUp, sunDirection, uniforms.chartEastWorldAndReserved.xyz, uniforms.chartUpWorldAndReserved.xyz,
                uniforms.chartSouthWorldAndReserved.xyz, planetRadiusMeters, surfaceElevationMeters, uniforms.atmosphericOptics);
        }
    }
    const float sunlight = directSolarVisibility * saturate(rawSolarFacing);

    // Physical direct Moonlight (strictly matte Lambertian on rock/ice; lunar glitter on liquid water).
    const float3 directLunarLightTint = evaluateSurfaceLunarLightTintRgb(
        uniforms.cascadeAnchorSurfacePointAndReserved.w, atmospherePressureScale);
    float3 moonDirectionUnit = float3(0.0, 1.0, 0.0), directMoonTransmittance = float3(-1.0, -1.0, -1.0);
    float3 directMoonIrradianceOverPi = float3(0.0, 0.0, 0.0);
    const float lunarIrradianceScale = uniforms.localMoonDirectionAndIrradianceScale.w;
    const float moonDirectionLength = length(uniforms.localMoonDirectionAndIrradianceScale.xyz);
    if (lunarIrradianceScale > 1.0e-5 && moonDirectionLength > 1.0e-5) {
        moonDirectionUnit = uniforms.localMoonDirectionAndIrradianceScale.xyz / moonDirectionLength;
        float directMoonVisibility = smoothstep(-0.02, 0.04, dot(radialUp, moonDirectionUnit)) * (1.0 - 0.86 * roofOcclusion);
        if (directMoonVisibility > 0.0 && (dot(solidMacroNormal, moonDirectionUnit) > -0.06 || waterWeight > 0.0) && sunlight < 0.05) {
            directMoonVisibility *= evaluateSurfaceHorizonShadow(
                uniforms.surfaceClipmap, horizonShadowStart.chartMeters, horizonShadowStart.elevationMeters, radialUp,
                moonDirectionUnit, planetRadiusMeters, 0.0085, clipmapOuterFadeWeight, baseClipmapRingIndex, 12,
                horizonShadowStart.minimumStartDistanceMeters);
            if (atmospherePressureScale > 0.0) {
                directMoonVisibility *= evaluateSurfaceChartCloudShadow(
                    radialUp, moonDirectionUnit, uniforms.chartEastWorldAndReserved.xyz, uniforms.chartUpWorldAndReserved.xyz,
                    uniforms.chartSouthWorldAndReserved.xyz, planetRadiusMeters, surfaceElevationMeters, uniforms.atmosphericOptics);
            }
        }
        directMoonIrradianceOverPi = evaluateSurfaceDirectMoonIrradianceOverPiWithLookup(
            atmosphereDirectTransmittanceTexture, atmosphereLookupUniforms, surfacePointMeters, moonDirectionUnit,
            planetRadiusMeters, uniforms.solarIrradianceAndLightingOptions.w, atmospherePressureScale, uniforms.atmosphericOptics,
            directLunarLightTint, directMoonVisibility, lunarIrradianceScale, directMoonTransmittance);
        if (directMoonVisibility <= 0.0) directMoonTransmittance = float3(-1.0, -1.0, -1.0);
    }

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
    float3 reflectedRadiance = float3(0.0, 0.0, 0.0);
    if (waterWeight < 0.995) {
        float4 resolvedOpticalChannels = input.surfaceOpticalChannels;
        resolvedOpticalChannels.y *= 1.0 - smoothstep(0.15, 0.35, shadowOriginElevationMeters - surfaceElevationMeters);
        const bool evaluateLayeredStack = layeredSurfaceEnabled && (waterWeight < 0.98);
        const SurfaceMicroReliefSample microRelief = evaluateSurfaceMicroReliefAndStrata(
            voxelCoordinates, uniforms.surfaceGrid.xy, surfaceElevationMeters, horizontalFootprintMeters,
            verticalFootprintMeters, solidMacroNormal, radialUp, viewDirectionUnit, eyeDistanceMeters,
            resolvedOpticalChannels, mineralGrainScale, input.geologicalStructure, evaluateLayeredStack);
        if (evaluateLayeredStack) {
            const int lithologyCode = int(round(input.chunkLayerRegimesAndIce.x));
            const PreparedSurfaceDetailFrame detailFrame = prepareSurfaceDetailFrame(
                voxelCoordinates, uniforms.surfaceGrid.xy, uniforms.surfaceGrid.z, materialDerivativeX,
                materialDerivativeY, solidMacroNormal, radialUp, viewDirectionUnit, sunDirection, eyeDistanceMeters,
                input.geologicalStructure, lithologyCode == 1 || lithologyCode == 4);
            const SurfacePhysicalLayerResult layeredSurface = evaluatePhysicalSurfaceLayerStack(
                surfaceDetailNormalHeightCavityArray, surfaceDetailMaterialArray, detailFrame, baseSurfaceAlbedo,
                resolvedOpticalChannels, input.surfaceLayerCoverAndCurvature, input.chunkLayerRegimesAndIce, microRelief,
                solidMacroNormal, radialUp, viewDirectionUnit, horizontalFootprintMeters, waterWeight,
                positionDerivativeX, positionDerivativeY, soilAndSnowCoverDerivatives);
            reflectedRadiance = evaluateDielectricSolidSurfaceRadiance(
                layeredSurface.albedoRgb, layeredSurface.perturbedNormalUnit, solidMacroNormal, viewDirectionUnit,
                layeredSurface.resolvedOpticalChannels, layeredSurface.unresolvedNormalVariance,
                layeredSurface.snowCrystalSparkle, diffuseSkyAndBounceIrradiance, sunDirection,
                directSolarIrradianceOverPi, moonDirectionUnit, directMoonIrradianceOverPi, flashlightSample,
                layeredSurface.cavityAmbientOcclusion, saturate(layeredSurface.cavityAmbientOcclusion * (1.0 - 0.65 * roofOcclusion)),
                layeredSurface.directHeightMicroShadow, true, layeredSurface.vegetationVelvetWeight);
        } else {
            const float3 solidSurfaceAlbedo = resolveSolidSurfaceAlbedoWithMicroSnow(
                baseSurfaceAlbedo, microRelief, resolvedOpticalChannels, waterWeight);
            reflectedRadiance = evaluateDielectricSolidSurfaceRadiance(
                solidSurfaceAlbedo, microRelief.perturbedNormalUnit, solidMacroNormal, viewDirectionUnit,
                resolvedOpticalChannels, microRelief.unresolvedNormalVariance, microRelief.snowCrystalSparkle,
                diffuseSkyAndBounceIrradiance, sunDirection, directSolarIrradianceOverPi, moonDirectionUnit,
                directMoonIrradianceOverPi, flashlightSample, 1.0, saturate(1.0 - 0.65 * roofOcclusion), 1.0, false, 0.0);
        }
    }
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
    const float3 surfaceRadiance = applySurfaceAtmosphericAndCloudAerialPerspectiveWithLookup(
        volumetricCloudShapeTexture, volumetricCloudDetailTexture, aerialPerspectiveInscatterTexture,
        aerialPerspectiveOpticalDepthTexture, atmosphereLookupUniforms, reflectedRadiance + input.emissionRadianceAndTemperature.xyz,
        surfacePointMeters, input.surfaceOffsetFromEyeMeters, uniforms.localObserverAndSolarRadiusRadians.xyz,
        uniforms.localSunAndCellsPerSide.xyz, uniforms.solarIrradianceAndLightingOptions.x,
        uniforms.localMoonDirectionAndIrradianceScale.xyz, lunarIrradianceScale, planetRadiusMeters,
        uniforms.solarIrradianceAndLightingOptions.w, atmospherePressureScale, uniforms.localObserverAndSolarRadiusRadians.w,
        uniforms.atmosphericOptics, uniforms.localEclipseGeometry, uniforms.regionalGeometry.y != 0u,
        uniforms.chartEastWorldAndReserved.xyz, uniforms.chartUpWorldAndReserved.xyz, uniforms.chartSouthWorldAndReserved.xyz,
        input.clipPosition.xy, uniforms.cascadeAnchorSurfacePointAndReserved.w);
    return resolveSurfaceDisplayOutput(surfaceRadiance, 1.0, uniforms.cameraExposureScale, uniforms.linearHdrOutput > 0.5);
}
