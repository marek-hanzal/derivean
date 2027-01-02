#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceCloudAerialPerspective.slang"
#include "world/HighCirrusCloudSheet.slang"
#include "world/PlanetaryRayGeometry.slang"
#include "world/SkyAtmosphericShell.slang"
#include "world/VolumetricCloudShell.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceSkyUniforms> uniforms : register(b0, space3);
#else
ConstantBuffer<PlanetSurfaceSkyUniforms> uniforms;
#endif

[[vk::binding(0, 2)]] Sampler3D<half4> volumetricCloudShapeTexture : register(t0, space2) : register(s0, space2);
[[vk::binding(1, 2)]] Sampler3D<half4> volumetricCloudDetailTexture : register(t1, space2) : register(s1, space2);

struct PlanetSurfaceSkyAtmosphereOutput {
    half4 inscatterRadiance : SV_Target0;
    half4 viewOpticalDepth : SV_Target1;
};

// Offscreen half-resolution atmospheric shell, 3D volumetric cumulus, and high-altitude ice cirrus pass.
// Outputs linear HDR atmospheric + cloud inscatter (Target0) and spectral RGB optical depth (Target1)
// so the full-resolution PlanetSurfaceSky composite preserves crisp analytical Sun/Moon/stars and horizon.
[shader("fragment")]
PlanetSurfaceSkyAtmosphereOutput fragmentMain(PlanetSurfaceSkyVertexOutput input) {
    const float3 observerPositionMeters = uniforms.observerPositionMeters.xyz;
    const float planetRadiusMeters = uniforms.atmosphericShellParameters.z;
    const float3 viewDirectionUnit = normalize(input.worldRay);
    const PlanetaryRayFrame rayFrame = buildPlanetaryRayFrame(observerPositionMeters, viewDirectionUnit);
    const float requestedOccluderRadiusMeters =
        uniforms.observerPositionMeters.w > 0.0 ? uniforms.observerPositionMeters.w : planetRadiusMeters;
    const float effectiveOccluderRadiusMeters =
        evaluateEffectiveSolidOccluderRadius(requestedOccluderRadiusMeters, rayFrame.observerRadiusMeters);
    const bool occludedBySolidPlanet = (rayFrame.observerProjectionMeters < 0.0) &&
        (rayFrame.impactDistanceSquared < effectiveOccluderRadiusMeters * effectiveOccluderRadiusMeters);
    const float limbCosine = clamp(effectiveOccluderRadiusMeters / max(rayFrame.observerRadiusMeters, 1.0), 0.0, 1.0);
    const float limbSine = sqrt(max(0.0, 1.0 - limbCosine * limbCosine));
    const float rayUpwardSine = rayFrame.observerProjectionMeters / max(rayFrame.observerRadiusMeters, 1.0);
    // Rays pitching more than ~2.6 degrees below the solid-planet occluder limb sit strictly behind solid terrain
    // and outside bilinear upsampling support of above-horizon sky texels, skipping wasted cloud/sky raymarches.
    const bool deeplyOccludedBySolidPlanet = occludedBySolidPlanet && (rayUpwardSine < -(limbSine + 0.045));

    const float atmospherePressureScale = uniforms.atmosphericShellParameters.x;
    float3 totalTransmittance = float3(1.0, 1.0, 1.0);
    float3 totalInscatter = float3(0.0, 0.0, 0.0);

    if (atmospherePressureScale > 0.0 && !deeplyOccludedBySolidPlanet) {
        const float3 sunDirectionUnit = uniforms.layout.sunDirectionAndIrradianceScale.xyz;
        const float solarLuminosityScale = uniforms.layout.sunDirectionAndIrradianceScale.w;
        const float densityScaleHeightMeters = uniforms.atmosphericShellParameters.y;
        const float solarAngularRadiusRadians = asin(clamp(uniforms.layout.solarDiscAndEclipseModes.x, 0.0, 1.0));
        const bool enableLunarEclipse = uniforms.layout.solarDiscAndEclipseModes.w > 0.5;
        const float lunarEclipseUmbraWeight = uniforms.worldUp.w * smoothstep(0.0, 0.25, atmospherePressureScale);

        const VolumetricCloudDualCrossingSample cloudSample = evaluateVolumetricCloudDeck3D(
            volumetricCloudShapeTexture, volumetricCloudDetailTexture,
            viewDirectionUnit, sunDirectionUnit, solarLuminosityScale,
            uniforms.layout.moonDirectionAndAngularRadius.xyz, uniforms.worldRight.w,
            observerPositionMeters, planetRadiusMeters, densityScaleHeightMeters,
            solarAngularRadiusRadians, uniforms.atmosphericOptics, input.clipPosition.xy,
            uniforms.layout.eclipseGeometry, enableLunarEclipse, -1.0, lunarEclipseUmbraWeight
        );
        const HighCirrusDualCrossingSample cirrusSample = evaluateHighCirrusCloudSheet(
            viewDirectionUnit, sunDirectionUnit, solarLuminosityScale, observerPositionMeters,
            planetRadiusMeters, densityScaleHeightMeters, solarAngularRadiusRadians,
            uniforms.atmosphericOptics, uniforms.layout.eclipseGeometry, enableLunarEclipse
        );
        const AtmosphericDualCrossingCloudInputs cloudLayers =
            buildOrderedCloudLayersFromDualCrossings(cloudSample, cirrusSample);
        totalInscatter = evaluateAtmosphericShellRadiance(
            viewDirectionUnit, sunDirectionUnit, solarLuminosityScale, observerPositionMeters,
            planetRadiusMeters, densityScaleHeightMeters, atmospherePressureScale,
            solarAngularRadiusRadians, uniforms.atmosphericOptics, totalTransmittance, -1.0,
            uniforms.layout.eclipseGeometry, enableLunarEclipse, true, cloudLayers,
            requestedOccluderRadiusMeters
        );
    }

    PlanetSurfaceSkyAtmosphereOutput output;
    output.inscatterRadiance = half4(clampLinearRadianceToSafeHalf3(totalInscatter), half(1.0h));
    // Store spectral Beer-Lambert optical depth (-log(T)) instead of linear transmittance so hardware bilinear
    // upsampling interpolates exponentially (physically exact geometric mean of T, zero bright-disc leaks across
    // steep cloud-top edges, and full float16 precision across 7 decades [1e-7, 1.0]). Solid-planet-occluded texels
    // write opaque optical depth (32.0) so below-horizon texels never leak single-span transmittance above the limb.
    const float3 spectralOpticalDepth = occludedBySolidPlanet
        ? float3(32.0, 32.0, 32.0)
        : -log(clamp(totalTransmittance, float3(1.0e-7, 1.0e-7, 1.0e-7), float3(1.0, 1.0, 1.0)));
    output.viewOpticalDepth = half4(half3(clamp(spectralOpticalDepth, float3(0.0), float3(32.0))), half(1.0h));
    return output;
}
