#include "planet-surface/AtmosphereLookupUniforms.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "three-band-terrain/BreaklineMeshletCommon.slang"
#include "three-band-terrain/ThreeBandSurfaceShading.slang"

[[vk::binding(3, 2)]] Sampler3D volumetricCloudShapeTexture : register(t3, space2) : register(s3, space2);
[[vk::binding(4, 2)]] Sampler3D volumetricCloudDetailTexture : register(t4, space2) : register(s4, space2);
[[vk::binding(5, 2)]] Sampler3D aerialPerspectiveInscatterTexture : register(t5, space2) : register(s5, space2);
[[vk::binding(6, 2)]] Sampler3D aerialPerspectiveOpticalDepthTexture : register(t6, space2) : register(s6, space2);
[[vk::binding(7, 2)]] Sampler2D atmosphereDirectTransmittanceTexture : register(t7, space2) : register(s7, space2);

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space3);
ConstantBuffer<AtmosphereLookupSamplingUniforms> atmosphereLookupUniforms : register(b1, space3);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
ConstantBuffer<AtmosphereLookupSamplingUniforms> atmosphereLookupUniforms;
#endif

// Band C (65.5..262.1 km) curved spherical horizon ring fragment shading: combines precomputed directional ridge
// horizon cast shadows, planetary eclipse visibility, dielectric shading, and Hillaire (2020) aerial perspective.
[shader("fragment")]
float4 fragmentMain(HorizonRingVertexOutput input) : SV_Target {
    const float3 radialUp = normalize(input.planetCenteredPosition);
    const float3 curvedNormal = normalize(input.worldCurvedNormal);
    const float planetRadiusMeters = max(uniforms.eyeMetersAndRadius.w, 1.0);
    const float3 surfacePointMeters = input.planetCenteredPosition * planetRadiusMeters;
    const float2 chartPositionMeters = input.materialCoordinatesMeters.xz;

    const float clipmapOuterFadeWeight = computeClipmapOuterFadeWeight(uniforms.surfaceClipmap, chartPositionMeters);
    const int baseClipmapRingIndex =
        clipmapOuterFadeWeight > 0.0 ? resolveBaseClipmapRing(uniforms.surfaceClipmap, chartPositionMeters) : 4;
    const SurfaceSolarEclipseContext solarContext =
        evaluateSurfaceSolarEclipseContext(uniforms, input.planetCenteredPosition, radialUp);
    const float distantRidgeShadowVisibility = saturate(input.linearAlbedoAndDistantShadowVisibility.w);
    const float directSolarVisibility =
        solarContext.horizonFraction * solarContext.solarEclipseVisibility * distantRidgeShadowVisibility;
    const float4 resolvedOpticalChannels = float4(
        input.opticalChannelsAndTemperature.x, input.opticalChannelsAndTemperature.y, 0.0,
        input.opticalChannelsAndTemperature.z);

    return evaluateThreeBandShadedSurfaceOutput(
        volumetricCloudShapeTexture, volumetricCloudDetailTexture, aerialPerspectiveInscatterTexture,
        aerialPerspectiveOpticalDepthTexture, atmosphereDirectTransmittanceTexture, atmosphereLookupUniforms, uniforms,
        input.linearAlbedoAndDistantShadowVisibility.xyz, curvedNormal, curvedNormal, radialUp, surfacePointMeters,
        input.surfaceOffsetFromEyeMeters, chartPositionMeters, input.clipPosition.xy, planetRadiusMeters,
        resolvedOpticalChannels, input.opticalChannelsAndTemperature.w, directSolarVisibility,
        solarContext.horizonFraction, solarContext.solarEclipseVisibility, solarContext.sunDirectionUnit,
        float3(0.0, 1.0, 0.0), float3(0.0, 0.0, 0.0), 1.0, clipmapOuterFadeWeight, baseClipmapRingIndex);
}
