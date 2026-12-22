#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceFaceCoordinates.slang"
#include "planet-surface/SurfaceFlashlight.slang"
#include "planet-surface/SurfaceLightingClipmap.slang"
#include "planet-surface/SurfaceMaterialGrain.slang"
#include "planet-surface/SurfaceVoxelGrid.slang"
#include "world/CameraDisplayTransform.slang"
#include "world/SkyAtmosphericShell.slang"
#include "world/VolumetricCloudShell.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space3);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
#endif

static const float3 directLunarLightTint = float3(0.90, 0.94, 1.00);

// Strictly matte Lambertian diffuse reflectance (zero specular glare) driven by authoritative Voronoi albedo,
// passive matte micro-grain, multi-ring heightfield horizon shadows (Max 1988), direct physical Moonlight
// (Russell 1916; Kieffer & Stone 2005), world-space horizon ambient occlusion (Jimenez et al. 2016), unified
// 1-bounce colored global illumination (sunlit rock + moonlit rock + incandescent lava), Planck blackbody
// emission, matte handheld flashlight, optional atmospheric shell, and 16.5 exposure-value AgX tone mapping.
[shader("fragment")]
float4 fragmentMain(PlanetSurfaceVertexOutput input) : SV_Target {
    const float3 radialUp = normalize(input.planetCenteredPosition);
    const float3 surfaceNormal = normalize(input.radialNormal);
    const float planetRadiusMeters = uniforms.eyeMetersAndRadius.w;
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
    float sunlight = horizonFraction * saturate(dot(surfaceNormal, sunDirection)) * solarEclipseVisibility;

    const float3 voxelCoordinates = input.materialCoordinatesMeters * float(uniforms.surfaceGrid.z);
    const float2 faceCoordinates = readSurfaceFaceCoordinates(voxelCoordinates, input.materialFaceAxis);
    const float matteAlbedoGrainScale =
        evaluateSurfaceMatteAlbedoGrain(voxelCoordinates, faceCoordinates, uniforms.surfaceGrid.xy, input.materialFaceAxis);

    // Strictly Lambertian diffuse illumination; upwardFacing contrast keeps fine voxel risers readable.
    // Surfaces inside rock overhang cavities receive physical sky and sun roof occlusion while keeping flashlight lighting.
    const float roofOcclusion = saturate(input.matteAlbedoAndOcclusion.w);
    sunlight *= (1.0 - 0.86 * roofOcclusion);
    const bool daylightEnabled = uniforms.solarIrradianceAndLightingOptions.y > 0.5;
    if (daylightEnabled && sunlight > 0.0) {
        sunlight *= evaluateSurfaceHorizonShadow(
            uniforms.surfaceClipmap,
            chartPositionMeters,
            surfaceElevationMeters,
            radialUp,
            sunDirection,
            planetRadiusMeters,
            uniforms.localObserverAndSolarRadiusRadians.w,
            clipmapOuterFadeWeight,
            baseClipmapRingIndex
        );
        // Fast analytic planetary cloud-deck shadow attenuation (2-octave macro weather lookup, zero raymarch loop,
        // coherent with both sky volumetric clouds and orbital ThermalGlobe cloud shadows).
        if (uniforms.solarIrradianceAndLightingOptions.z > 0.0) {
            sunlight *= evaluateSurfaceChartCloudShadow(
                radialUp, sunDirection, uniforms.chartEastWorldAndReserved.xyz, uniforms.chartUpWorldAndReserved.xyz,
                uniforms.chartSouthWorldAndReserved.xyz, planetRadiusMeters, surfaceElevationMeters,
                uniforms.atmosphericOptics);
        }
    }

    // Physical direct Moonlight (strictly matte Lambertian, scaled by phase & inverse-square orbital distance).
    float3 directMoonIrradiance = float3(0.0, 0.0, 0.0);
    const float lunarIrradianceScale = uniforms.localMoonDirectionAndIrradianceScale.w;
    if (daylightEnabled && lunarIrradianceScale > 1.0e-5) {
        const float3 moonDirection = normalize(uniforms.localMoonDirectionAndIrradianceScale.xyz);
        const float moonHorizon = smoothstep(-0.02, 0.04, dot(radialUp, moonDirection));
        float moonlight = moonHorizon * saturate(dot(surfaceNormal, moonDirection)) * (1.0 - 0.86 * roofOcclusion);
        if (moonlight > 0.0 && sunlight < 0.05) {
            moonlight *= evaluateSurfaceHorizonShadow(
                uniforms.surfaceClipmap,
                chartPositionMeters,
                surfaceElevationMeters,
                radialUp,
                moonDirection,
                planetRadiusMeters,
                0.0085,
                clipmapOuterFadeWeight,
                baseClipmapRingIndex
            );
        }
        directMoonIrradiance = directLunarLightTint * (moonlight * lunarIrradianceScale);
    }

    float terrainSkyVisibility = 1.0;
    float3 unifiedBounceIrradiance = float3(0.0, 0.0, 0.0);
    samplePreintegratedTerrainOcclusionAndBounce(
        uniforms.surfaceClipmap,
        chartPositionMeters,
        radialUp,
        surfaceNormal,
        clipmapOuterFadeWeight,
        baseClipmapRingIndex,
        terrainSkyVisibility,
        unifiedBounceIrradiance
    );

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
    const float atmospherePressureScale = uniforms.solarIrradianceAndLightingOptions.z;
    const float solarElevationFactor = smoothstep(-0.14, 0.22, dot(radialUp, sunDirection)) * solarEclipseVisibility;
    const float atmosphericPresence = smoothstep(0.0, 0.25, atmospherePressureScale);
    // Keep airless vacuum and deep night ambient unchanged; under sunlit atmospheres, let physical spectral sky-dome
    // irradiance carry the daylight ambient rather than washing out golden hour and twilight shadows with white fill.
    const float atmosphericWhiteFloorScale =
        daylightEnabled ? lerp(1.0, 0.22, atmosphericPresence * solarElevationFactor) : 1.0;
    const float baseAmbientIrradiance =
        (0.020 + 0.016 * upwardFacing) * verticalFaceContrast * effectiveAmbientOcclusion *
        (1.0 - 0.35 * roofOcclusion) * atmosphericWhiteFloorScale;
    const float daylightSkyDomeIrradiance = daylightEnabled
        ? (0.020 * (1.0 - atmosphericPresence) * horizonFraction * uniforms.solarIrradianceAndLightingOptions.x *
           effectiveAmbientOcclusion * (1.0 - 0.50 * roofOcclusion))
        : 0.0;
    const float3 surfacePointMeters = input.planetCenteredPosition * planetRadiusMeters;
    float3 directSunTransmittance = float3(1.0, 1.0, 1.0);
    float3 atmosphericSkyDomeTint = float3(0.0, 0.0, 0.0);
    if (daylightEnabled && atmospherePressureScale > 0.0) {
        const float horizonSkyVisibility = terrainSkyVisibility * terrainSkyVisibility * (1.0 - 0.80 * roofOcclusion);
        evaluateSurfaceAtmosphericLighting(
            surfacePointMeters, surfaceNormal, sunDirection, planetRadiusMeters,
            uniforms.solarIrradianceAndLightingOptions.w, atmospherePressureScale,
            uniforms.localObserverAndSolarRadiusRadians.w, uniforms.atmosphericOptics, horizonSkyVisibility,
            directSunTransmittance, atmosphericSkyDomeTint
        );
    }
    const float3 thermalSkyDomeAmbient =
        (daylightEnabled && atmospherePressureScale > 0.0)
            ? (max(uniforms.atmosphericOptics.lowerBoundaryThermalRadianceAndFogExtinction.xyz, float3(0.0, 0.0, 0.0)) *
               (0.18 * saturate(uniforms.atmosphericOptics.mieOpticalDepthAndMultiScatterWeight.w) *
                effectiveAmbientOcclusion * (1.0 - 0.50 * roofOcclusion)))
            : float3(0.0, 0.0, 0.0);
    const float3 atmosphericSkyDomeBoost =
        (daylightEnabled && atmospherePressureScale > 0.0)
            ? (atmosphericSkyDomeTint *
                   (uniforms.atmosphericOptics.absorptionOpticalDepthAndSkyIrradianceBoost.w * solarElevationFactor *
                    uniforms.solarIrradianceAndLightingOptions.x * effectiveAmbientOcclusion *
                    (1.0 - 0.50 * roofOcclusion)) +
               thermalSkyDomeAmbient)
            : float3(0.0, 0.0, 0.0);
    const float3 directAndSkyIrradiance = daylightEnabled
        ? (float3(baseAmbientIrradiance + daylightSkyDomeIrradiance) +
           directSunTransmittance *
               (referenceSolarIrradianceOverPi * sunlight * uniforms.solarIrradianceAndLightingOptions.x) +
           atmosphericSkyDomeBoost + directMoonIrradiance)
        : float3(baseAmbientIrradiance);
    const float3 flashlightIrradiance = evaluateSurfaceFlashlightIrradiance(
        input.surfaceOffsetFromEyeMeters,
        surfaceNormal,
        uniforms.flashlightOriginOffsetAndRangeMeters,
        uniforms.flashlightDirectionAndPower,
        uniforms.flashlightConeAndReferenceDistance
    );

    const float3 matteAlbedo = max(input.matteAlbedoAndOcclusion.xyz, float3(0.0)) * matteAlbedoGrainScale;
    const float3 reflectedRadiance =
        matteAlbedo * (directAndSkyIrradiance + unifiedBounceIrradiance + flashlightIrradiance);
    // Authoritative Planck blackbody emission directly from committed physical temperature (zero fabricated jitter);
    // grazing vertical riser contrast reflects silicate dielectric directional Fresnel emissivity drop.
    const float thermalStepRelief =
        lerp(1.0, lerp(0.68, 1.0, smoothstep(0.45, 0.95, upwardFacing)), closeRiserDetailWeight);
    const float3 emissionRadiance = input.emissionRadianceAndTemperature.xyz * thermalStepRelief;
    float3 surfaceRadiance = reflectedRadiance + emissionRadiance;

    // Physical atmospheric aerial perspective (strictly 0.0 on airless Year-0 world).
    if (atmospherePressureScale > 0.0 && daylightEnabled) {
        const float3 viewOffsetMeters = surfacePointMeters - uniforms.localObserverAndSolarRadiusRadians.xyz;
        const float viewDistanceMeters = length(viewOffsetMeters);
        if (viewDistanceMeters > 1.0e-3) {
            float3 transmittance = float3(1.0);
            const float3 inscatter = evaluateAtmosphericShellRadiance(
                viewOffsetMeters / viewDistanceMeters,
                uniforms.localSunAndCellsPerSide.xyz,
                uniforms.solarIrradianceAndLightingOptions.x,
                uniforms.localObserverAndSolarRadiusRadians.xyz,
                planetRadiusMeters,
                uniforms.solarIrradianceAndLightingOptions.w,
                atmospherePressureScale,
                uniforms.localObserverAndSolarRadiusRadians.w,
                uniforms.atmosphericOptics,
                transmittance,
                viewDistanceMeters,
                uniforms.localEclipseGeometry,
                uniforms.regionalGeometry.y != 0u);
            surfaceRadiance = surfaceRadiance * transmittance + inscatter;
        }
    }

    const float cameraExposure = uniforms.cameraExposureScale > 0.0 ? uniforms.cameraExposureScale : 0.94;
    if (uniforms.geomorphAndOutputParameters.z > 0.5) {
        float3 exposedRadiance = max(surfaceRadiance * cameraExposure, float3(0.0, 0.0, 0.0));
        if (uniforms.voxelGridVisible != 0u && closeRiserDetailWeight > 0.001) {
            exposedRadiance *= 1.0 - 0.42 * closeRiserDetailWeight * evaluateSurfaceVoxelGrid(faceCoordinates);
        }
        return float4(min(exposedRadiance, float3(65000.0, 65000.0, 65000.0)), 1.0);
    }
    const float3 displayLinear = applyAgxToneMapping(surfaceRadiance, cameraExposure);
    float3 color = encodeLinearToSrgb(displayLinear);
    if (uniforms.voxelGridVisible != 0u && closeRiserDetailWeight > 0.001) {
        color *= 1.0 - 0.22 * closeRiserDetailWeight * evaluateSurfaceVoxelGrid(faceCoordinates);
    }
    return float4(color, 1.0);
}
