#include "planet-surface/DynamicSurfaceVoxelCommon.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceFlashlight.slang"
#include "planet-surface/SurfaceMaterialGrain.slang"
#include "planet-surface/SurfaceShadingEpilogue.slang"
#include "world/VolumetricCloudShell.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space3);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
#endif

// Strictly matte Lambertian diffuse reflectance (zero specular shine) + passive sub-voxel rock/iron micro-grain
// + authoritative Planck blackbody thermal emission feeding directly into the linear HDR + Bloom + AgX pipeline.
[shader("fragment")]
float4 fragmentMain(DynamicSurfaceVoxelVertexOutput input) : SV_Target {
    const float3 radialUp = normalize(input.planetCenteredPosition);
    const float3 surfaceNormal = normalize(input.surfaceNormal);
    const float planetRadiusMeters = max(uniforms.eyeMetersAndRadius.w, 1.0);

    const bool hasSolarDisc = uniforms.localEclipseGeometry.sunCenterAndRadius.w > 0.0;
    const float3 toSun = uniforms.localEclipseGeometry.sunCenterAndRadius.xyz - input.planetCenteredPosition;
    const float3 sunDirection = hasSolarDisc ? normalize(toSun) : normalize(uniforms.localSunAndCellsPerSide.xyz);

    const float horizonFraction = hasSolarDisc
        ? evaluateSolarDiscHorizonFraction(toSun, uniforms.localEclipseGeometry.sunCenterAndRadius.w, radialUp)
        : (dot(radialUp, sunDirection) > 0.0 ? 1.0 : 0.0);
    const float solarEclipseVisibility =
        (horizonFraction > 0.0 && uniforms.regionalGeometry.y != 0u)
            ? evaluatePlanetSolarVisibility(input.planetCenteredPosition, radialUp, uniforms.localEclipseGeometry)
            : 1.0;
    float sunlight = horizonFraction * saturate(dot(surfaceNormal, sunDirection)) * solarEclipseVisibility;

    const float3 voxelWorldMeters = input.planetCenteredPosition * planetRadiusMeters;
    const bool daylightEnabled = uniforms.solarIrradianceAndLightingOptions.y > 0.5;
    if (daylightEnabled && sunlight > 0.0 && uniforms.solarIrradianceAndLightingOptions.z > 0.0) {
        const float voxelAltitudeMeters = length(voxelWorldMeters) - planetRadiusMeters;
        sunlight *= evaluateSurfaceChartCloudShadow(
            radialUp, sunDirection, uniforms.chartEastWorldAndReserved.xyz, uniforms.chartUpWorldAndReserved.xyz,
            uniforms.chartSouthWorldAndReserved.xyz, planetRadiusMeters, voxelAltitudeMeters,
            uniforms.atmosphericOptics);
    }
    const float atmospherePressureScale = uniforms.solarIrradianceAndLightingOptions.z;
    float3 directMoonIrradiance = float3(0.0, 0.0, 0.0);
    const float lunarIrradianceScale = uniforms.localMoonDirectionAndIrradianceScale.w;
    if (daylightEnabled && lunarIrradianceScale > 1.0e-5) {
        const float moonDirectionLength = length(uniforms.localMoonDirectionAndIrradianceScale.xyz);
        if (moonDirectionLength > 1.0e-5) {
            const float3 moonDirection = uniforms.localMoonDirectionAndIrradianceScale.xyz / moonDirectionLength;
            const float moonHorizon = smoothstep(-0.02, 0.04, dot(radialUp, moonDirection));
            const float moonFacing = saturate(dot(surfaceNormal, moonDirection));
            const float3 directLunarLightTint = evaluateSurfaceLunarLightTintRgb(
                uniforms.cascadeAnchorSurfacePointAndReserved.w, atmospherePressureScale
            );
            directMoonIrradiance = evaluateSurfaceDirectMoonIrradianceOverPi(
                voxelWorldMeters, moonDirection, planetRadiusMeters, uniforms.solarIrradianceAndLightingOptions.w,
                atmospherePressureScale, uniforms.atmosphericOptics, directLunarLightTint, moonHorizon,
                lunarIrradianceScale
            ) * moonFacing;
        }
    }

    const float upwardFacing = 0.5 + 0.5 * dot(surfaceNormal, radialUp);
    const float solarElevationFactor = smoothstep(-0.14, 0.22, dot(radialUp, sunDirection)) * solarEclipseVisibility;
    const float atmosphericPresence = smoothstep(0.0, 0.25, atmospherePressureScale);
    const float atmosphericWhiteFloorScale =
        daylightEnabled ? lerp(1.0, 0.22, atmosphericPresence * solarElevationFactor) : 1.0;
    const float baseAmbientIrradiance = (0.022 + 0.018 * upwardFacing) * atmosphericWhiteFloorScale;
    const float daylightSkyDomeIrradiance = daylightEnabled
        ? (0.024 * (1.0 - atmosphericPresence) * horizonFraction * uniforms.solarIrradianceAndLightingOptions.x)
        : 0.0;
    float3 directSunTransmittance = float3(1.0, 1.0, 1.0);
    float3 atmosphericSkyDomeBoost = float3(0.0, 0.0, 0.0);
    evaluateSurfaceAtmosphericDirectAndSkyIrradiance(
        voxelWorldMeters, surfaceNormal, sunDirection, planetRadiusMeters,
        uniforms.solarIrradianceAndLightingOptions.w, atmospherePressureScale,
        uniforms.localObserverAndSolarRadiusRadians.w, uniforms.solarIrradianceAndLightingOptions.x,
        solarElevationFactor, 1.0, 1.0, uniforms.atmosphericOptics, daylightEnabled, directSunTransmittance,
        atmosphericSkyDomeBoost
    );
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

    // Anti-aliased passive matte micro-grain per voxel face (zero fabricated emission).
    const uint materialSeed = asuint(input.matteAlbedoAndSeed.w);
    const float2 subTexelCoordinates = input.localFaceUv * 8.0;
    const float subTexelFootprint = max(length(ddx(subTexelCoordinates)), length(ddy(subTexelCoordinates)));
    const float subTexelWeight = 1.0 - smoothstep(0.35, 0.90, subTexelFootprint);
    const uint2 subTexel = uint2(clamp(floor(subTexelCoordinates), float2(0.0, 0.0), float2(7.0, 7.0)));
    const float grainSample = surfaceGrainHash(uint3(subTexel, materialSeed ^ (input.faceAxis * 37u)));
    const float faceToneSample = surfaceGrainHash(uint3(materialSeed, input.faceAxis + 11u, 73u));
    const float matteGrainScale =
        clamp(1.0 + 0.14 * (grainSample * 2.0 - 1.0) * subTexelWeight + 0.08 * (faceToneSample * 2.0 - 1.0), 0.80, 1.20);

    const float3 matteAlbedo = max(input.matteAlbedoAndSeed.xyz, float3(0.0, 0.0, 0.0)) * matteGrainScale;
    const float3 reflectedRadiance = matteAlbedo * (directAndSkyIrradiance + flashlightIrradiance);
    const float3 voxelRadiance = applySurfaceAtmosphericAerialPerspective(
        reflectedRadiance + input.emissionRadianceAndTemperature.xyz, voxelWorldMeters,
        uniforms.localObserverAndSolarRadiusRadians.xyz, uniforms.localSunAndCellsPerSide.xyz,
        uniforms.solarIrradianceAndLightingOptions.x, planetRadiusMeters, uniforms.solarIrradianceAndLightingOptions.w,
        atmospherePressureScale, uniforms.localObserverAndSolarRadiusRadians.w, uniforms.atmosphericOptics,
        uniforms.localEclipseGeometry, uniforms.regionalGeometry.y != 0u, daylightEnabled
    );

    return resolveSurfaceDisplayOutput(
        voxelRadiance, 1.0, uniforms.cameraExposureScale, uniforms.geomorphAndOutputParameters.z > 0.5
    );
}
