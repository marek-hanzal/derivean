#include "planet-surface/AtmosphereLookupUniforms.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceCloudAerialPerspective.slang"
#include "planet-surface/SurfaceDielectricShading.slang"
#include "planet-surface/SurfaceFaceCoordinates.slang"
#include "planet-surface/SurfaceFlashlight.slang"
#include "planet-surface/SurfaceLightingClipmap.slang"
#include "planet-surface/SurfaceMaterialGrain.slang"
#include "planet-surface/SurfaceShadingEpilogue.slang"
#include "planet-surface/SurfaceVoxelGrid.slang"
#include "world/SurfaceWaterOptics.slang"
#include "world/SurfaceWaterWaveDetail.slang"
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

// Dielectric GGX microfacet PBR solid rock/strata/snow/wet-film + dielectric water Fresnel/Cox-Munk with heightfield
// horizon shadows (Max 1988), Moonlight (Russell 1916; Kieffer & Stone 2005), horizon AO/1-bounce GI (Jimenez et al.
// 2016), Planck blackbody emission, froxel aerial perspective (Hillaire 2020), and AgX tone mapping (docs/credits.md).
[shader("fragment")]
float4 fragmentMain(PlanetSurfaceVertexOutput input) : SV_Target {
    const float3 radialUp = normalize(input.planetCenteredPosition);
    const float3 surfaceNormal = normalize(input.radialNormal);
    const float planetRadiusMeters = uniforms.eyeMetersAndRadius.w;
    const float3 surfacePointMeters = input.planetCenteredPosition * planetRadiusMeters;
    const float2 chartPositionMeters = input.materialCoordinatesMeters.xz;
    const float horizontalHalfCellMeters = 0.5 / float(uniforms.surfaceGrid.z);
    const float horizontalSign = dot(surfaceNormal, radialUp) >= 0.0 ? 1.0 : -1.0;
    const float surfaceElevationMeters = input.materialCoordinatesMeters.y +
        (input.materialFaceAxis == 1u ? (horizontalSign * horizontalHalfCellMeters) : 0.0);
    const float clipmapOuterFadeWeight = computeClipmapOuterFadeWeight(uniforms.surfaceClipmap, chartPositionMeters);
    const int baseClipmapRingIndex =
        clipmapOuterFadeWeight > 0.0 ? resolveBaseClipmapRing(uniforms.surfaceClipmap, chartPositionMeters) : 4;

    const bool hasSolarDisc = uniforms.localEclipseGeometry.sunCenterAndRadius.w > 0.0;
    const float3 toSun = uniforms.localEclipseGeometry.sunCenterAndRadius.xyz - input.planetCenteredPosition;
    const float3 sunDirection = hasSolarDisc ? normalize(toSun) : uniforms.localSunAndCellsPerSide.xyz;
    const float horizonFraction = hasSolarDisc ?
        evaluateSolarDiscHorizonFraction(toSun, uniforms.localEclipseGeometry.sunCenterAndRadius.w, radialUp) :
        (dot(radialUp, sunDirection) > 0.0 ? 1.0 : 0.0);
    const float solarEclipseVisibility =
        (horizonFraction > 0.0 && uniforms.regionalGeometry.y != 0u)
            ? evaluatePlanetSolarVisibility(input.planetCenteredPosition, radialUp, uniforms.localEclipseGeometry)
            : 1.0;
    const float solarFacing = saturate(dot(surfaceNormal, sunDirection));

    const float3 voxelCoordinates = input.materialCoordinatesMeters * float(uniforms.surfaceGrid.z);
    const float2 faceCoordinates = readSurfaceFaceCoordinates(voxelCoordinates, input.materialFaceAxis);
    const float roofOcclusion = saturate(input.matteAlbedoAndOcclusion.w);
    const float flatWaterMask = smoothstep(0.75, 0.92, dot(surfaceNormal, radialUp));
    const float waterWeight = saturate(input.liquidWaterAndGrainScale.x) * flatWaterMask;
    const float mineralGrainScale = saturate(input.liquidWaterAndGrainScale.y);
    const float eyeDistanceMeters = length(input.surfaceOffsetFromEyeMeters);
    const float3 viewDirectionUnit = -input.surfaceOffsetFromEyeMeters / max(eyeDistanceMeters, 1.0e-5);
    const float atmospherePressureScale = uniforms.solarIrradianceAndLightingOptions.z;
    float directSolarVisibility = horizonFraction * solarEclipseVisibility * (1.0 - 0.86 * roofOcclusion);
    const bool daylightEnabled = uniforms.solarIrradianceAndLightingOptions.y > 0.5;
    if (daylightEnabled && directSolarVisibility > 0.0 && (solarFacing > 0.0 || waterWeight > 0.0)) {
        directSolarVisibility *= evaluateSurfaceHorizonShadow(
            uniforms.surfaceClipmap, chartPositionMeters, surfaceElevationMeters, radialUp, sunDirection,
            planetRadiusMeters, uniforms.localObserverAndSolarRadiusRadians.w, clipmapOuterFadeWeight,
            baseClipmapRingIndex);
        if (atmospherePressureScale > 0.0) {
            directSolarVisibility *= evaluateSurfaceChartCloudShadow(
                radialUp, sunDirection, uniforms.chartEastWorldAndReserved.xyz, uniforms.chartUpWorldAndReserved.xyz,
                uniforms.chartSouthWorldAndReserved.xyz, planetRadiusMeters, surfaceElevationMeters,
                uniforms.atmosphericOptics);
        }
    }
    const float sunlight = directSolarVisibility * solarFacing;

    // Physical direct Moonlight (strictly matte Lambertian on rock/ice; lunar glitter on liquid water).
    const float3 directLunarLightTint = evaluateSurfaceLunarLightTintRgb(
        uniforms.cascadeAnchorSurfacePointAndReserved.w, atmospherePressureScale);
    float3 moonDirectionUnit = float3(0.0, 1.0, 0.0);
    float3 directMoonTransmittance = float3(-1.0, -1.0, -1.0);
    float3 directMoonIrradianceOverPi = float3(0.0, 0.0, 0.0);
    const float lunarIrradianceScale = uniforms.localMoonDirectionAndIrradianceScale.w;
    const float moonDirectionLength = length(uniforms.localMoonDirectionAndIrradianceScale.xyz);
    if (daylightEnabled && lunarIrradianceScale > 1.0e-5 && moonDirectionLength > 1.0e-5) {
        moonDirectionUnit = uniforms.localMoonDirectionAndIrradianceScale.xyz / moonDirectionLength;
        const float moonHorizon = smoothstep(-0.02, 0.04, dot(radialUp, moonDirectionUnit));
        const float moonFacing = saturate(dot(surfaceNormal, moonDirectionUnit));
        float directMoonVisibility = moonHorizon * (1.0 - 0.86 * roofOcclusion);
        if (directMoonVisibility > 0.0 && (moonFacing > 0.0 || waterWeight > 0.0) && sunlight < 0.05) {
            directMoonVisibility *= evaluateSurfaceHorizonShadow(
                uniforms.surfaceClipmap, chartPositionMeters, surfaceElevationMeters, radialUp, moonDirectionUnit,
                planetRadiusMeters, 0.0085, clipmapOuterFadeWeight, baseClipmapRingIndex);
            if (atmospherePressureScale > 0.0) {
                directMoonVisibility *= evaluateSurfaceChartCloudShadow(
                    radialUp, moonDirectionUnit, uniforms.chartEastWorldAndReserved.xyz,
                    uniforms.chartUpWorldAndReserved.xyz, uniforms.chartSouthWorldAndReserved.xyz,
                    planetRadiusMeters, surfaceElevationMeters, uniforms.atmosphericOptics);
            }
        }
        directMoonIrradianceOverPi = evaluateSurfaceDirectMoonIrradianceOverPiWithLookup(
            atmosphereDirectTransmittanceTexture, atmosphereLookupUniforms, surfacePointMeters, moonDirectionUnit,
            planetRadiusMeters, uniforms.solarIrradianceAndLightingOptions.w, atmospherePressureScale,
            uniforms.atmosphericOptics, directLunarLightTint, directMoonVisibility, lunarIrradianceScale,
            directMoonTransmittance);
        if (directMoonVisibility <= 0.0) {
            directMoonTransmittance = float3(-1.0, -1.0, -1.0);
        }
    }

    float terrainSkyVisibility = 1.0;
    float3 unifiedBounceIrradiance = float3(0.0, 0.0, 0.0);
    samplePreintegratedTerrainOcclusionAndBounce(
        uniforms.surfaceClipmap, chartPositionMeters, radialUp, surfaceNormal, clipmapOuterFadeWeight,
        baseClipmapRingIndex, terrainSkyVisibility, unifiedBounceIrradiance);

    const float geomorphStartMeters = uniforms.geomorphAndOutputParameters.x;
    const float geomorphEndMeters = uniforms.geomorphAndOutputParameters.y;
    const float closeRiserDetailWeight = geomorphEndMeters > geomorphStartMeters
        ? (1.0 - smoothstep(geomorphStartMeters, geomorphEndMeters, eyeDistanceMeters))
        : 1.0;
    const float upwardFacing = 0.5 + 0.5 * dot(surfaceNormal, radialUp);
    const float verticalFaceContrast =
        lerp(1.0, lerp(0.70, 1.0, smoothstep(0.45, 0.95, upwardFacing)), closeRiserDetailWeight);
    const float effectiveAmbientOcclusion = lerp(0.18, 1.0, terrainSkyVisibility);
    const float solarElevationFactor = smoothstep(-0.14, 0.22, dot(radialUp, sunDirection)) * solarEclipseVisibility;
    const float atmosphericPresence = smoothstep(0.0, 0.25, atmospherePressureScale);
    const float atmosphericWhiteFloorScale =
        daylightEnabled ? lerp(1.0, 0.22, atmosphericPresence * solarElevationFactor) : 1.0;
    const float baseAmbientIrradiance =
        (0.020 + 0.016 * upwardFacing) * verticalFaceContrast * effectiveAmbientOcclusion *
        (1.0 - 0.35 * roofOcclusion) * atmosphericWhiteFloorScale;
    const float skyDomeOcclusionFactor = effectiveAmbientOcclusion * (1.0 - 0.50 * roofOcclusion);
    const float daylightSkyDomeIrradiance = daylightEnabled
        ? (0.020 * (1.0 - atmosphericPresence) * horizonFraction * uniforms.solarIrradianceAndLightingOptions.x *
           skyDomeOcclusionFactor)
        : 0.0;
    const float horizonSkyVisibility = terrainSkyVisibility * terrainSkyVisibility * (1.0 - 0.80 * roofOcclusion);
    float3 directSunTransmittance = float3(1.0, 1.0, 1.0);
    float3 atmosphericSkyDomeBoost = float3(0.0, 0.0, 0.0);
    evaluateSurfaceAtmosphericDirectAndSkyIrradianceWithLookup(
        atmosphereDirectTransmittanceTexture, atmosphereLookupUniforms, surfacePointMeters, surfaceNormal,
        sunDirection, planetRadiusMeters, uniforms.solarIrradianceAndLightingOptions.w, atmospherePressureScale,
        uniforms.localObserverAndSolarRadiusRadians.w, uniforms.solarIrradianceAndLightingOptions.x,
        solarElevationFactor, horizonSkyVisibility, skyDomeOcclusionFactor, uniforms.atmosphericOptics, daylightEnabled,
        directSunTransmittance, atmosphericSkyDomeBoost);
    const float3 diffuseSkyAndBounceIrradiance =
        (daylightEnabled
             ? (float3(baseAmbientIrradiance + daylightSkyDomeIrradiance) + atmosphericSkyDomeBoost)
             : float3(baseAmbientIrradiance)) +
        unifiedBounceIrradiance;
    const float3 directSolarIrradianceOverPi = daylightEnabled
        ? (directSunTransmittance *
           (referenceSolarIrradianceOverPi * directSolarVisibility * uniforms.solarIrradianceAndLightingOptions.x))
        : float3(0.0, 0.0, 0.0);
    const SurfaceFlashlightLightSample flashlightSample = evaluateSurfaceFlashlightLightSample(
        input.surfaceOffsetFromEyeMeters, uniforms.flashlightOriginOffsetAndRangeMeters,
        uniforms.flashlightDirectionAndPower, uniforms.flashlightConeAndReferenceDistance);

    const float3 baseSurfaceAlbedo = max(input.matteAlbedoAndOcclusion.xyz, float3(0.0));
    const float horizontalFootprintMeters =
        max(length(ddx(input.materialCoordinatesMeters)), length(ddy(input.materialCoordinatesMeters)));
    const float verticalFootprintMeters = max(abs(ddx(surfaceElevationMeters)), abs(ddy(surfaceElevationMeters)));
    float3 reflectedRadiance = float3(0.0, 0.0, 0.0);
    if (waterWeight < 0.995) {
        float4 resolvedOpticalChannels = input.surfaceOpticalChannels;
        const SurfaceMicroReliefSample microRelief = evaluateSurfaceMicroReliefAndStrata(
            voxelCoordinates, uniforms.surfaceGrid.xy, surfaceElevationMeters, horizontalFootprintMeters,
            verticalFootprintMeters, surfaceNormal, radialUp, viewDirectionUnit, eyeDistanceMeters,
            resolvedOpticalChannels, mineralGrainScale);
        const float3 solidSurfaceAlbedo = resolveSolidSurfaceAlbedoWithMicroSnow(
            baseSurfaceAlbedo, microRelief, resolvedOpticalChannels, waterWeight);
        reflectedRadiance = evaluateDielectricSolidSurfaceRadiance(
            solidSurfaceAlbedo, microRelief.perturbedNormalUnit, surfaceNormal, viewDirectionUnit,
            resolvedOpticalChannels, microRelief.unresolvedNormalVariance, microRelief.snowCrystalSparkle,
            diffuseSkyAndBounceIrradiance, sunDirection, directSolarIrradianceOverPi, moonDirectionUnit,
            directMoonIrradianceOverPi, flashlightSample, daylightEnabled);
    }
    if (waterWeight > 0.0) {
        float unresolvedWaveSlopeVariance = 0.0015;
        const float3 waterNormal = evaluateOceanWaveSurfaceNormalAndVariance(
            oceanWaveSwellFieldTexture, oceanWaveChopFieldTexture, uniforms.oceanWaveField, surfaceNormal, radialUp,
            viewDirectionUnit, input.surfaceOffsetFromEyeMeters + uniforms.eyeMetersAndRadius.xyz, eyeDistanceMeters,
            planetRadiusMeters, uniforms.chartEastWorldAndReserved.xyz, uniforms.chartUpWorldAndReserved.xyz,
            uniforms.chartSouthWorldAndReserved.xyz, unresolvedWaveSlopeVariance);
        const float waterEffectiveRoughness =
            evaluateToksvigWaterRoughness(liquidWaterMicroRoughness, unresolvedWaveSlopeVariance);
        WaterEnvironmentDome waterEnvironmentDome;
        waterEnvironmentDome.skyDomeReflectionRadianceRgb = evaluateWaterReflectedSkyRadiance(
            surfacePointMeters, waterNormal, radialUp, viewDirectionUnit, sunDirection,
            uniforms.solarIrradianceAndLightingOptions.x, solarEclipseVisibility, horizonFraction,
            directSunTransmittance, uniforms.localMoonDirectionAndIrradianceScale.xyz, lunarIrradianceScale,
            directLunarLightTint, planetRadiusMeters, uniforms.solarIrradianceAndLightingOptions.w,
            atmospherePressureScale, skyDomeOcclusionFactor, uniforms.atmosphericOptics, daylightEnabled,
            directMoonTransmittance);
        waterEnvironmentDome.skyDomeDiffuseIrradianceRgb = diffuseSkyAndBounceIrradiance;
        waterEnvironmentDome.emissiveSkyPhenomenaRadianceRgb = float3(0.0, 0.0, 0.0);

        WaterSurfaceLightAccumulator waterLights = makeEmptyWaterSurfaceLightAccumulator();
        if (daylightEnabled) {
            accumulateWaterDirectionalLight(
                waterLights, makeWaterDirectionalLight(sunDirection, directSolarIrradianceOverPi, 0.0),
                waterNormal, viewDirectionUnit, waterEffectiveRoughness);
            accumulateWaterDirectionalLight(
                waterLights, makeWaterDirectionalLight(moonDirectionUnit, directMoonIrradianceOverPi, 0.0),
                waterNormal, viewDirectionUnit, waterEffectiveRoughness);
        }
        if (flashlightSample.valid > 0.0) {
            accumulateWaterDirectionalLight(
                waterLights,
                makeWaterDirectionalLight(flashlightSample.directionToLightUnit, flashlightSample.incidentIrradianceRgb,
                                          0.06),
                waterNormal, viewDirectionUnit, waterEffectiveRoughness);
        }
        const float3 waterReflectedRadiance = evaluateWaterSurfaceRadiance(
            baseSurfaceAlbedo, waterNormal, viewDirectionUnit, waterEffectiveRoughness, waterEnvironmentDome,
            waterLights);
        reflectedRadiance = lerp(reflectedRadiance, waterReflectedRadiance, waterWeight);
    }
    const float thermalStepRelief =
        lerp(1.0, lerp(0.68, 1.0, smoothstep(0.45, 0.95, upwardFacing)), closeRiserDetailWeight);
    const float3 emissionRadiance = input.emissionRadianceAndTemperature.xyz * thermalStepRelief;
    const float3 surfaceRadiance = applySurfaceAtmosphericAndCloudAerialPerspectiveWithLookup(
        volumetricCloudShapeTexture, volumetricCloudDetailTexture, aerialPerspectiveInscatterTexture,
        aerialPerspectiveOpticalDepthTexture, atmosphereLookupUniforms, reflectedRadiance + emissionRadiance,
        surfacePointMeters, input.surfaceOffsetFromEyeMeters, uniforms.localObserverAndSolarRadiusRadians.xyz,
        uniforms.localSunAndCellsPerSide.xyz, uniforms.solarIrradianceAndLightingOptions.x,
        uniforms.localMoonDirectionAndIrradianceScale.xyz, lunarIrradianceScale, planetRadiusMeters,
        uniforms.solarIrradianceAndLightingOptions.w, atmospherePressureScale,
        uniforms.localObserverAndSolarRadiusRadians.w, uniforms.atmosphericOptics, uniforms.localEclipseGeometry,
        uniforms.regionalGeometry.y != 0u, daylightEnabled, uniforms.chartEastWorldAndReserved.xyz,
        uniforms.chartUpWorldAndReserved.xyz, uniforms.chartSouthWorldAndReserved.xyz, input.clipPosition.xy,
        uniforms.cascadeAnchorSurfacePointAndReserved.w);
    const float voxelGridDarkeningWeight =
        (uniforms.voxelGridVisible != 0u && closeRiserDetailWeight > 0.001)
            ? (closeRiserDetailWeight * evaluateSurfaceVoxelGrid(faceCoordinates) * (1.0 - 0.90 * waterWeight))
            : 0.0;
    return resolveSurfaceDisplayOutput(surfaceRadiance, 1.0, uniforms.cameraExposureScale,
                                       uniforms.geomorphAndOutputParameters.z > 0.5, voxelGridDarkeningWeight);
}
