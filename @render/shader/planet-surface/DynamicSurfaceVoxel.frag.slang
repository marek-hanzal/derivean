#include "planet-surface/DynamicSurfaceVoxelCommon.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceFlashlight.slang"
#include "planet-surface/SurfaceMaterialGrain.slang"
#include "world/CameraDisplayTransform.slang"
#include "world/SkyAtmosphericShell.slang"
#include "world/VolumetricCloudShell.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space3);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
#endif

static const float3 kDirectLunarTint = float3(0.90, 0.94, 1.00);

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
    float3 directMoonIrradiance = float3(0.0, 0.0, 0.0);
    const float lunarIrradianceScale = uniforms.localMoonDirectionAndIrradianceScale.w;
    if (daylightEnabled && lunarIrradianceScale > 1.0e-5) {
        const float3 moonDirection = normalize(uniforms.localMoonDirectionAndIrradianceScale.xyz);
        const float moonHorizon = smoothstep(-0.02, 0.04, dot(radialUp, moonDirection));
        const float moonlight = moonHorizon * saturate(dot(surfaceNormal, moonDirection));
        directMoonIrradiance = kDirectLunarTint * (moonlight * lunarIrradianceScale);
    }

    const float upwardFacing = 0.5 + 0.5 * dot(surfaceNormal, radialUp);
    const float atmospherePressureScale = uniforms.solarIrradianceAndLightingOptions.z;
    const float solarElevationFactor = smoothstep(-0.14, 0.22, dot(radialUp, sunDirection)) * solarEclipseVisibility;
    const float atmosphericPresence = smoothstep(0.0, 0.25, atmospherePressureScale);
    const float atmosphericWhiteFloorScale =
        daylightEnabled ? lerp(1.0, 0.22, atmosphericPresence * solarElevationFactor) : 1.0;
    const float baseAmbientIrradiance = (0.022 + 0.018 * upwardFacing) * atmosphericWhiteFloorScale;
    const float daylightSkyDomeIrradiance = daylightEnabled
        ? (0.024 * (1.0 - atmosphericPresence) * horizonFraction * uniforms.solarIrradianceAndLightingOptions.x)
        : 0.0;
    float3 directSunTransmittance = float3(1.0, 1.0, 1.0);
    float3 atmosphericSkyDomeTint = float3(0.0, 0.0, 0.0);
    if (daylightEnabled && atmospherePressureScale > 0.0) {
        evaluateSurfaceAtmosphericLighting(
            voxelWorldMeters, surfaceNormal, sunDirection, planetRadiusMeters,
            uniforms.solarIrradianceAndLightingOptions.w, atmospherePressureScale,
            uniforms.localObserverAndSolarRadiusRadians.w, uniforms.atmosphericOptics, 1.0, directSunTransmittance,
            atmosphericSkyDomeTint
        );
    }
    const float3 thermalSkyDomeAmbient =
        (daylightEnabled && atmospherePressureScale > 0.0)
            ? (max(uniforms.atmosphericOptics.lowerBoundaryThermalRadianceAndFogExtinction.xyz, float3(0.0, 0.0, 0.0)) *
               (0.18 * saturate(uniforms.atmosphericOptics.mieOpticalDepthAndMultiScatterWeight.w)))
            : float3(0.0, 0.0, 0.0);
    const float3 atmosphericSkyDomeBoost =
        (daylightEnabled && atmospherePressureScale > 0.0)
            ? (atmosphericSkyDomeTint *
                   (uniforms.atmosphericOptics.absorptionOpticalDepthAndSkyIrradianceBoost.w * solarElevationFactor *
                    uniforms.solarIrradianceAndLightingOptions.x) +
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
    float3 voxelRadiance = reflectedRadiance + input.emissionRadianceAndTemperature.xyz;

    // Optional physical atmospheric aerial perspective (strictly 0.0 on airless worlds).
    if (atmospherePressureScale > 0.0 && daylightEnabled) {
        const float3 viewOffsetMeters = voxelWorldMeters - uniforms.localObserverAndSolarRadiusRadians.xyz;
        const float viewDistanceMeters = length(viewOffsetMeters);
        if (viewDistanceMeters > 1.0e-3) {
            float3 transmittance = float3(1.0, 1.0, 1.0);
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
            voxelRadiance = voxelRadiance * transmittance + inscatter;
        }
    }

    const float cameraExposure = uniforms.cameraExposureScale > 0.0 ? uniforms.cameraExposureScale : 0.94;
    if (uniforms.geomorphAndOutputParameters.z > 0.5) {
        const float3 exposedRadiance = max(voxelRadiance * cameraExposure, float3(0.0, 0.0, 0.0));
        return float4(min(exposedRadiance, float3(65000.0, 65000.0, 65000.0)), 1.0);
    }
    const float3 displayLinear = applyAgxToneMapping(voxelRadiance, cameraExposure);
    return float4(encodeLinearToSrgb(displayLinear), 1.0);
}
