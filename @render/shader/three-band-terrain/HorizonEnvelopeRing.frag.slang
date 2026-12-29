#include "planet-surface/AtmosphereLookupUniforms.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceMagmaCrustField.slang"
#include "planet-surface/SurfaceMagmaCrustUniforms.slang"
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
ConstantBuffer<MagmaCrustShaderUniforms> magmaCrustUniforms : register(b2, space3);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
ConstantBuffer<AtmosphereLookupSamplingUniforms> atmosphereLookupUniforms;
ConstantBuffer<MagmaCrustShaderUniforms> magmaCrustUniforms;
#endif

// Band C (60..220+ km adaptive) curved spherical horizon ring fragment shading: combines precomputed directional ridge
// horizon cast shadows, seamless distant molten-ocean thermal emission, raw grey Fallback parity, distant ocean/sea-ice
// envelope, and Hillaire (2020) aerial perspective.
[shader("fragment")]
float4 fragmentMain(HorizonRingVertexOutput input) : SV_Target {
    const float3 materialDerivativeX = ddx(input.materialCoordinatesMeters);
    const float3 materialDerivativeY = ddy(input.materialCoordinatesMeters);

    const float3 radialUp = normalize(input.planetCenteredPosition);
    const float3 curvedNormal = normalize(input.worldCurvedNormal);
    const float planetRadiusMeters = max(uniforms.eyeMetersAndRadius.w, 1.0);
    const float3 surfacePointMeters = input.planetCenteredPosition * planetRadiusMeters;
    const float2 chartPositionMeters = input.materialCoordinatesMeters.xz;
    const float eyeDistanceMeters = length(input.surfaceOffsetFromEyeMeters);

    const float clipmapOuterFadeWeight = computeClipmapOuterFadeWeight(uniforms.surfaceClipmap, chartPositionMeters);
    const int baseClipmapRingIndex =
        clipmapOuterFadeWeight > 0.0 ? resolveBaseClipmapRing(uniforms.surfaceClipmap, chartPositionMeters) : 4;
    const SurfaceSolarEclipseContext solarContext =
        evaluateSurfaceSolarEclipseContext(uniforms, input.planetCenteredPosition, radialUp);
    const float distantRidgeShadowVisibility = saturate(input.linearAlbedoAndDistantShadowVisibility.w);
    const float directSolarVisibility =
        solarContext.horizonFraction * solarContext.solarEclipseVisibility * distantRidgeShadowVisibility;

    float3 resolvedAlbedo = input.linearAlbedoAndDistantShadowVisibility.xyz;
    float resolvedRoughness = input.opticalChannelsAndTemperature.x;
    float resolvedTemperatureKelvin = input.opticalChannelsAndTemperature.w;
    const float moltenPlateWeight = saturate(input.moltenPlateFlag);
    if (magmaCrustUniforms.stateParameters.x > 0.5 && moltenPlateWeight > 1.0e-3) {
        const float magmaRadiusMeters = max(magmaCrustUniforms.anchorSurfaceChartAndRadius.w, 10000.0);
        const float2 scaledChart = chartPositionMeters / magmaRadiusMeters;
        const float squaredOffset = dot(scaledChart, scaledChart);
        const float lengthFactor = sqrt(1.0 + squaredOffset);
        const float inverseLengthFactor = 1.0 / lengthFactor;
        const float3 fragmentSurfaceChart = float3(
            chartPositionMeters.x * inverseLengthFactor,
            -magmaRadiusMeters * squaredOffset * inverseLengthFactor / (1.0 + lengthFactor),
            chartPositionMeters.y * inverseLengthFactor);
        const float3 deltaSurfaceChart = fragmentSurfaceChart - magmaCrustUniforms.anchorSurfaceChartAndRadius.xyz;
        const float3 deltaWorldMeters =
            deltaSurfaceChart.x * uniforms.chartEastWorldAndReserved.xyz +
            deltaSurfaceChart.y * uniforms.chartUpWorldAndReserved.xyz +
            deltaSurfaceChart.z * uniforms.chartSouthWorldAndReserved.xyz;
        const float horizontalFootprintMeters =
            max(max(length(materialDerivativeX.xz), length(materialDerivativeY.xz)), 16.0);
        const GpuMagmaCrustFieldSample magmaField = evaluateGpuMagmaCrustField(
            magmaCrustUniforms, deltaWorldMeters, uniforms.chartEastWorldAndReserved.xyz,
            uniforms.chartUpWorldAndReserved.xyz, uniforms.chartSouthWorldAndReserved.xyz, materialDerivativeX,
            materialDerivativeY, max(resolvedTemperatureKelvin, magmaCrustUniforms.stateParameters.z + 50.0),
            clamp(horizontalFootprintMeters, 16.0, 4096.0), eyeDistanceMeters);
        resolvedAlbedo = lerp(resolvedAlbedo, float3(0.028, 0.026, 0.026), moltenPlateWeight);
        resolvedRoughness = lerp(resolvedRoughness, 0.55, moltenPlateWeight);
        resolvedTemperatureKelvin =
            lerp(resolvedTemperatureKelvin, magmaField.surfaceTemperatureKelvin, moltenPlateWeight);
    }

    const float4 resolvedOpticalChannels =
        float4(resolvedRoughness, input.opticalChannelsAndTemperature.y, 0.0, input.opticalChannelsAndTemperature.z);

    return evaluateThreeBandShadedSurfaceOutput(
        volumetricCloudShapeTexture, volumetricCloudDetailTexture, aerialPerspectiveInscatterTexture,
        aerialPerspectiveOpticalDepthTexture, atmosphereDirectTransmittanceTexture, atmosphereLookupUniforms, uniforms,
        resolvedAlbedo, curvedNormal, curvedNormal, radialUp, surfacePointMeters,
        input.surfaceOffsetFromEyeMeters, chartPositionMeters, input.clipPosition.xy, planetRadiusMeters,
        resolvedOpticalChannels, resolvedTemperatureKelvin, directSolarVisibility,
        solarContext.horizonFraction, solarContext.solarEclipseVisibility, solarContext.sunDirectionUnit,
        float3(0.0, 1.0, 0.0), float3(0.0, 0.0, 0.0), 1.0, clipmapOuterFadeWeight, baseClipmapRingIndex);
}
