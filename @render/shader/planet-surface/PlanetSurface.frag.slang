#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceCloudAerialPerspective.slang"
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
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
#endif

[[vk::binding(3, 2)]] Sampler3D volumetricCloudShapeTexture : register(t3, space2) : register(s3, space2);
[[vk::binding(4, 2)]] Sampler3D volumetricCloudDetailTexture : register(t4, space2) : register(s4, space2);
[[vk::binding(5, 2)]] Sampler2D oceanWaveSwellFieldTexture : register(t5, space2) : register(s5, space2);
[[vk::binding(6, 2)]] Sampler2D oceanWaveChopFieldTexture : register(t6, space2) : register(s6, space2);

static const float3 directLunarLightTint = float3(0.90, 0.94, 1.00);

// Strictly matte Lambertian diffuse reflectance on solid rock/ice/magma and dielectric water Fresnel + Cox-Munk
// glitter on open liquid water, driven by authoritative Voronoi albedo, passive matte micro-grain, multi-ring
// heightfield horizon shadows (Max 1988), direct physical Moonlight (Russell 1916; Kieffer & Stone 2005),
// world-space horizon ambient occlusion (Jimenez et al. 2016), unified 1-bounce colored global illumination
// (sunlit rock + moonlit rock + incandescent lava), Planck blackbody emission, matte handheld flashlight,
// optional atmospheric shell, and 16.5 exposure-value AgX tone mapping.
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

    // Weight direct sunlight by the analytical fraction of the solar disc above the local spherical horizon.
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
    const float matteAlbedoGrainScale =
        evaluateSurfaceMatteAlbedoGrain(voxelCoordinates, faceCoordinates, uniforms.surfaceGrid.xy, input.materialFaceAxis);

    // Strictly Lambertian diffuse illumination on solid rock/ice/magma; dielectric Fresnel + Cox-Munk glitter on water.
    // Surfaces inside rock overhang cavities receive physical sky and sun roof occlusion while keeping flashlight lighting.
    const float roofOcclusion = saturate(input.matteAlbedoAndOcclusion.w);
    const float waterWeight = saturate(input.liquidWaterFraction);
    const float atmospherePressureScale = uniforms.solarIrradianceAndLightingOptions.z;
    float directSolarVisibility = horizonFraction * solarEclipseVisibility * (1.0 - 0.86 * roofOcclusion);
    const bool daylightEnabled = uniforms.solarIrradianceAndLightingOptions.y > 0.5;
    if (daylightEnabled && directSolarVisibility > 0.0 && (solarFacing > 0.0 || waterWeight > 0.0)) {
        directSolarVisibility *= evaluateSurfaceHorizonShadow(
            uniforms.surfaceClipmap, chartPositionMeters, surfaceElevationMeters, radialUp, sunDirection,
            planetRadiusMeters, uniforms.localObserverAndSolarRadiusRadians.w, clipmapOuterFadeWeight,
            baseClipmapRingIndex);
        // Fast analytic planetary cloud-deck shadow attenuation (2-octave macro weather lookup, zero raymarch loop,
        // coherent with both sky volumetric clouds and orbital ThermalGlobe cloud shadows).
        if (atmospherePressureScale > 0.0) {
            directSolarVisibility *= evaluateSurfaceChartCloudShadow(
                radialUp, sunDirection, uniforms.chartEastWorldAndReserved.xyz, uniforms.chartUpWorldAndReserved.xyz,
                uniforms.chartSouthWorldAndReserved.xyz, planetRadiusMeters, surfaceElevationMeters,
                uniforms.atmosphericOptics);
        }
    }
    const float sunlight = directSolarVisibility * solarFacing;

    // Physical direct Moonlight (strictly matte Lambertian on rock/ice; lunar glitter on liquid water).
    float3 moonDirectionUnit = float3(0.0, 1.0, 0.0);
    float3 directMoonIrradianceOverPi = float3(0.0, 0.0, 0.0);
    float3 directMoonIrradiance = float3(0.0, 0.0, 0.0);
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
        directMoonIrradianceOverPi = evaluateSurfaceDirectMoonIrradianceOverPi(
            surfacePointMeters, moonDirectionUnit, planetRadiusMeters, uniforms.solarIrradianceAndLightingOptions.w,
            atmospherePressureScale, uniforms.atmosphericOptics, directLunarLightTint, directMoonVisibility,
            lunarIrradianceScale);
        directMoonIrradiance = directMoonIrradianceOverPi * moonFacing;
    }

    float terrainSkyVisibility = 1.0;
    float3 unifiedBounceIrradiance = float3(0.0, 0.0, 0.0);
    samplePreintegratedTerrainOcclusionAndBounce(
        uniforms.surfaceClipmap, chartPositionMeters, radialUp, surfaceNormal, clipmapOuterFadeWeight,
        baseClipmapRingIndex, terrainSkyVisibility, unifiedBounceIrradiance);

    const float eyeDistanceMeters = length(input.surfaceOffsetFromEyeMeters);
    // Smoothly fade voxel-riser contrast and voxel grid overlay across the continuous geomorph range
    // (preserving full close-range voxel riser legibility with zero L-shaped LOD ring seam).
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
    // Keep airless vacuum and deep night ambient unchanged; under sunlit atmospheres, let physical spectral sky-dome
    // irradiance carry the daylight ambient rather than washing out golden hour and twilight shadows with white fill.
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
    evaluateSurfaceAtmosphericDirectAndSkyIrradiance(
        surfacePointMeters, surfaceNormal, sunDirection, planetRadiusMeters,
        uniforms.solarIrradianceAndLightingOptions.w, atmospherePressureScale,
        uniforms.localObserverAndSolarRadiusRadians.w, uniforms.solarIrradianceAndLightingOptions.x,
        solarElevationFactor, horizonSkyVisibility, skyDomeOcclusionFactor, uniforms.atmosphericOptics, daylightEnabled,
        directSunTransmittance, atmosphericSkyDomeBoost
    );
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
    const float3 flashlightIrradiance =
        flashlightSample.incidentIrradianceRgb * max(dot(surfaceNormal, flashlightSample.directionToLightUnit), 0.0);

    const float effectiveAlbedoGrainScale = lerp(matteAlbedoGrainScale, 1.0, waterWeight);
    const float3 matteAlbedo = max(input.matteAlbedoAndOcclusion.xyz, float3(0.0)) * effectiveAlbedoGrainScale;
    const float3 matteReflectedRadiance = matteAlbedo *
        (diffuseSkyAndBounceIrradiance + directSolarIrradianceOverPi * solarFacing + directMoonIrradiance +
         flashlightIrradiance);
    float3 reflectedRadiance = matteReflectedRadiance;
    if (waterWeight > 0.0) {
        const float3 viewDirectionUnit = -input.surfaceOffsetFromEyeMeters / max(eyeDistanceMeters, 1.0e-5);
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
            atmospherePressureScale, skyDomeOcclusionFactor, uniforms.atmosphericOptics, daylightEnabled);
        waterEnvironmentDome.skyDomeDiffuseIrradianceRgb = diffuseSkyAndBounceIrradiance;
        waterEnvironmentDome.emissiveSkyPhenomenaRadianceRgb = float3(0.0, 0.0, 0.0);

        WaterSurfaceLightAccumulator waterLights = makeEmptyWaterSurfaceLightAccumulator();
        if (daylightEnabled) {
            accumulateWaterDirectionalLight(
                waterLights, makeWaterDirectionalLight(sunDirection, directSolarIrradianceOverPi, 0.0),
                waterNormal, viewDirectionUnit, waterEffectiveRoughness);
            const float lunarOvercastTransmission = atmospherePressureScale > 0.0
                ? (1.0 - smoothstep(0.35, 0.85, saturate(uniforms.atmosphericOptics.mieOpticalDepthAndMultiScatterWeight.w)))
                : 1.0;
            accumulateWaterDirectionalLight(
                waterLights,
                makeWaterDirectionalLight(moonDirectionUnit, directMoonIrradianceOverPi * lunarOvercastTransmission, 0.0),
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
            matteAlbedo, waterNormal, viewDirectionUnit, waterEffectiveRoughness, waterEnvironmentDome, waterLights);
        reflectedRadiance = lerp(matteReflectedRadiance, waterReflectedRadiance, waterWeight);
    }
    // Authoritative Planck blackbody emission directly from committed physical temperature (zero fabricated jitter);
    // grazing vertical riser contrast reflects silicate dielectric directional Fresnel emissivity drop.
    const float thermalStepRelief =
        lerp(1.0, lerp(0.68, 1.0, smoothstep(0.45, 0.95, upwardFacing)), closeRiserDetailWeight);
    const float3 emissionRadiance = input.emissionRadianceAndTemperature.xyz * thermalStepRelief;
    const float3 surfaceRadiance = applySurfaceAtmosphericAndCloudAerialPerspective(
        volumetricCloudShapeTexture, volumetricCloudDetailTexture, reflectedRadiance + emissionRadiance,
        surfacePointMeters, input.surfaceOffsetFromEyeMeters, uniforms.localObserverAndSolarRadiusRadians.xyz,
        uniforms.localSunAndCellsPerSide.xyz, uniforms.solarIrradianceAndLightingOptions.x,
        uniforms.localMoonDirectionAndIrradianceScale.xyz, lunarIrradianceScale, planetRadiusMeters,
        uniforms.solarIrradianceAndLightingOptions.w, atmospherePressureScale,
        uniforms.localObserverAndSolarRadiusRadians.w, uniforms.atmosphericOptics, uniforms.localEclipseGeometry,
        uniforms.regionalGeometry.y != 0u, daylightEnabled, uniforms.chartEastWorldAndReserved.xyz,
        uniforms.chartUpWorldAndReserved.xyz, uniforms.chartSouthWorldAndReserved.xyz, input.clipPosition.xy
    );

    const float voxelGridDarkeningWeight =
        (uniforms.voxelGridVisible != 0u && closeRiserDetailWeight > 0.001)
            ? (closeRiserDetailWeight * evaluateSurfaceVoxelGrid(faceCoordinates) * (1.0 - 0.90 * waterWeight))
            : 0.0;
    return resolveSurfaceDisplayOutput(
        surfaceRadiance, 1.0, uniforms.cameraExposureScale, uniforms.geomorphAndOutputParameters.z > 0.5,
        voxelGridDarkeningWeight
    );
}
