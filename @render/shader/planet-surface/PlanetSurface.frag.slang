#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceFaceCoordinates.slang"
#include "planet-surface/SurfaceFlashlight.slang"
#include "planet-surface/SurfaceMaterialGrain.slang"
#include "planet-surface/SurfaceVoxelGrid.slang"
#include "world/CameraDisplayTransform.slang"
#include "world/SkyAtmosphericShell.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space3);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
#endif

// Strictly matte Lambertian diffuse reflectance (ZERO plastic specular / Fresnel / Phong glare)
// driven by committed Voronoi material albedo + passive matte micro-grain + strictly authoritative
// 16-bin Planck blackbody thermal emission + matte handheld flashlight + optional atmospheric shell
// + 16.5 EV AgX display transform.
[shader("fragment")]
float4 fragmentMain(PlanetSurfaceVertexOutput input) : SV_Target {
    const float3 radialUp = normalize(input.planetCenteredPosition);
    const float3 surfaceNormal = normalize(input.radialNormal);
    const bool hasSolarDisc = uniforms.localEclipseGeometry.sunCenterAndRadius.w > 0.0;
    const float3 toSun = uniforms.localEclipseGeometry.sunCenterAndRadius.xyz - input.planetCenteredPosition;
    const float3 sunDirection = hasSolarDisc ? normalize(toSun) : uniforms.localSunAndCellsPerSide.xyz;

    // Weight direct sunlight by the analytical fraction of the solar disc above the local spherical horizon.
    const float horizonFraction = hasSolarDisc ?
        evaluateSolarDiscHorizonFraction(toSun, uniforms.localEclipseGeometry.sunCenterAndRadius.w, radialUp) :
        (dot(radialUp, sunDirection) > 0.0 ? 1.0 : 0.0);
    float sunlight = horizonFraction * saturate(dot(surfaceNormal, sunDirection));
    if (sunlight > 0.0 && uniforms.regionalGeometry.y != 0u) {
        sunlight *= evaluatePlanetSolarVisibility(input.planetCenteredPosition, radialUp, uniforms.localEclipseGeometry);
    }

    const float3 voxelCoordinates = input.materialCoordinatesMeters * float(uniforms.surfaceGrid.z);
    const float2 faceCoordinates = readSurfaceFaceCoordinates(voxelCoordinates, input.materialFaceAxis);
    const float matteAlbedoGrainScale =
        evaluateSurfaceMatteAlbedoGrain(voxelCoordinates, faceCoordinates, uniforms.surfaceGrid.xy, input.materialFaceAxis);

    // Strictly Lambertian diffuse illumination; upwardFacing contrast keeps 0.125 m voxel risers readable.
    // Surfaces inside rock overhang cavities receive physical sky/sun roof occlusion while keeping flashlight lighting.
    const float roofOcclusion = saturate(input.matteAlbedoAndOcclusion.w);
    sunlight *= (1.0 - 0.86 * roofOcclusion);
    const bool daylightEnabled = uniforms.solarIrradianceAndLightingOptions.y > 0.5;
    const float upwardFacing = 0.5 + 0.5 * dot(surfaceNormal, radialUp);
    const float verticalFaceContrast = lerp(0.70, 1.0, smoothstep(0.45, 0.95, upwardFacing));
    const float ambientIrradiance =
        (0.020 + 0.016 * upwardFacing) * verticalFaceContrast * (1.0 - 0.35 * roofOcclusion);
    const float reflectedIrradiance = daylightEnabled
        ? (ambientIrradiance + 1.15 * sunlight * uniforms.solarIrradianceAndLightingOptions.x)
        : ambientIrradiance;
    const float3 flashlightIrradiance = evaluateSurfaceFlashlightIrradiance(
        input.surfaceOffsetFromEyeMeters,
        surfaceNormal,
        uniforms.flashlightOriginOffsetAndRangeMeters,
        uniforms.flashlightDirectionAndPower,
        uniforms.flashlightConeAndReferenceDistance
    );

    const float3 matteAlbedo = max(input.matteAlbedoAndOcclusion.xyz, float3(0.0)) * matteAlbedoGrainScale;
    const float3 reflectedRadiance = matteAlbedo * (float3(reflectedIrradiance) + flashlightIrradiance);
    // Authoritative Planck blackbody emission directly from committed physical temperature (zero fabricated jitter);
    // grazing vertical riser contrast reflects silicate dielectric directional Fresnel emissivity drop.
    const float thermalStepRelief = lerp(0.68, 1.0, smoothstep(0.45, 0.95, upwardFacing));
    const float3 emissionRadiance = input.emissionRadianceAndTemperature.xyz * thermalStepRelief;
    float3 surfaceRadiance = reflectedRadiance + emissionRadiance;

    // Physical atmospheric aerial perspective (strictly 0.0 on airless Year-0 world).
    const float atmospherePressureScale = uniforms.solarIrradianceAndLightingOptions.z;
    if (atmospherePressureScale > 0.0 && daylightEnabled) {
        const float planetRadiusMeters = uniforms.eyeMetersAndRadius.w;
        const float3 surfacePointMeters = input.planetCenteredPosition * planetRadiusMeters;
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
                transmittance,
                viewDistanceMeters);
            surfaceRadiance = surfaceRadiance * transmittance + inscatter;
        }
    }

    const float cameraExposure = uniforms.cameraExposureScale > 0.0 ? uniforms.cameraExposureScale : 0.94;
    const float3 displayLinear = applyAgxToneMapping(surfaceRadiance, cameraExposure);
    float3 color = encodeLinearToSrgb(displayLinear);
    if (uniforms.voxelGridVisible != 0u) {
        color *= 1.0 - 0.22 * evaluateSurfaceVoxelGrid(faceCoordinates);
    }
    return float4(color, 1.0);
}
