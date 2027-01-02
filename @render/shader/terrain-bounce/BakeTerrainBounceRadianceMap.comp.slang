// Single-pass 64x64 RGBA16F Terrain-to-Cloud Bounce Radiance Map compute baker (~0.04 ms, 32 KiB VRAM).
// Integrates SurfaceLightingClipmap outgoing terrain radiance (direct sun/moon + blackbody lava emission) and matte
// surface albedo coupled with Eddington overcast diffuse sky irradiance via the exact geometric multiple-reflection
// Ice Blink factor alpha_surface / (1 - alpha_surface * alpha_cloud) plus active thermal plume glow.
// Zero hardcoded biome branches: bright white Ice Blink over snow/ice, warm gold over desert, dark blue over ocean,
// and crimson-orange over magma/fissures emerge strictly from surface albedo and blackbody emission.
// References: Warren (2019); Hudson & Warren (2007); Key et al. (2001); Malinka et al. (2016) (docs/credits.md).
#include "planet-surface/SurfaceClipmapSampling.slang"
#include "terrain-bounce/TerrainBounceShared.slang"

#ifdef DERIVEAN_DXIL
Sampler2DArray heightRadianceClipmap : register(t0, space0) : register(s0, space0);
Sampler2DArray albedoClipmap : register(t1, space0) : register(s1, space0);
WTexture2D<float4> terrainBounceRadianceOutput : register(u0, space1);
ConstantBuffer<TerrainBounceBakeUniforms> bakeUniforms : register(b0, space2);
#else
// SDL's Metal compute ABI binds uniforms before buffers and sampled textures before writable storage textures.
ConstantBuffer<TerrainBounceBakeUniforms> bakeUniforms;
Sampler2DArray heightRadianceClipmap;
Sampler2DArray albedoClipmap;
WTexture2D<float4> terrainBounceRadianceOutput;
#endif

void sampleClipmapRadianceAndAlbedoAtChartPoint(
    float2 chartMeters, out float3 outgoingRadianceOut, out float3 matteAlbedoOut, out bool validOut
) {
    outgoingRadianceOut = float3(0.0, 0.0, 0.0);
    matteAlbedoOut = float3(0.0, 0.0, 0.0);
    validOut = false;

    float selectedLayer = -1.0;
    float4 selectedMetrics = float4(0.0, 0.0, 0.0, 0.0);
    if (!selectSurfaceClipmapRing(bakeUniforms.surfaceClipmap, chartMeters, 1, selectedLayer, selectedMetrics)) {
        return;
    }
    const float2 textureCoordinates = chartMeters * selectedMetrics.x;
    outgoingRadianceOut =
        max(heightRadianceClipmap.SampleLevel(float3(textureCoordinates, selectedLayer), 0.0).gba,
            float3(0.0, 0.0, 0.0));
    const float3 encodedAlbedo =
        saturate(albedoClipmap.SampleLevel(float3(textureCoordinates, selectedLayer), 0.0).rgb);
    matteAlbedoOut = encodedAlbedo * encodedAlbedo;
    validOut = true;
}

[numthreads(terrainBounceMapThreadGroupSize, terrainBounceMapThreadGroupSize, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    if (threadIdentifier.x >= terrainBounceMapResolutionTexels ||
        threadIdentifier.y >= terrainBounceMapResolutionTexels) {
        return;
    }

    const float texelSpacingMeters = bakeUniforms.originChartAndTexelSpacingMeters.z;
    const float2 texelCenterChartMeters =
        bakeUniforms.originChartAndTexelSpacingMeters.xy +
        (float2(threadIdentifier.xy) + float2(0.5, 0.5)) * texelSpacingMeters;

    const float3 diffuseSkyIrradianceRgb = max(bakeUniforms.diffuseSkyIrradianceAndCloudBaseAlbedo.xyz, float3(0.0));
    const float effectiveCloudBaseAlbedo = saturate(bakeUniforms.diffuseSkyIrradianceAndCloudBaseAlbedo.w);
    const float3 planetaryThermalFallbackRgb =
        max(bakeUniforms.planetaryThermalFallbackAndCloudShadowScale.xyz, float3(0.0));
    const float directCloudShadowScale = saturate(bakeUniforms.planetaryThermalFallbackAndCloudShadowScale.w);
    const bool clipmapAvailable = bakeUniforms.plumeCountClipmapAndPlanetRadius.y > 0.5;

    // 5-tap hemispherical-footprint disk filter (center + 4 rotated taps at +/-0.85 texel) integrates the wide terrain
    // patch visible from 1.5-5 km cloud bases smoothly in a single 0.03 ms pass without extra blur passes.
    static const float2 diskOffsets[5] = {
        float2(0.0, 0.0),
        float2(0.82, 0.34),
        float2(-0.34, 0.82),
        float2(-0.82, -0.34),
        float2(0.34, -0.82),
    };
    static const float diskWeights[5] = {0.32, 0.17, 0.17, 0.17, 0.17};

    float3 accumulatedBounceRadianceRgb = float3(0.0, 0.0, 0.0);
    float accumulatedAlbedoLuminance = 0.0;
    float validWeightSum = 0.0;

    if (clipmapAvailable) {
        [unroll]
        for (int tapIndex = 0; tapIndex < 5; ++tapIndex) {
            float3 sampleOutgoingRadiance = float3(0.0, 0.0, 0.0);
            float3 sampleMatteAlbedo = float3(0.0, 0.0, 0.0);
            bool sampleValid = false;
            sampleClipmapRadianceAndAlbedoAtChartPoint(
                texelCenterChartMeters + diskOffsets[tapIndex] * (texelSpacingMeters * 0.95), sampleOutgoingRadiance,
                sampleMatteAlbedo, sampleValid
            );
            if (!sampleValid) {
                continue;
            }
            // Exact geometric multiple-reflection amplification between surface albedo alpha_s and cloud base alpha_c:
            //   M(alpha_s, alpha_c) = 1 / (1 - alpha_s * alpha_c)
            // High-albedo snow/ice (alpha_s ~ 0.85) under overcast (alpha_c ~ 0.72) amplifies > 2.2x ("Ice Blink"),
            // while dark ocean (alpha_s ~ 0.04) stays cold dark slate ("Water Sky").
            const float3 iceBlinkAmplification =
                rcp(max(float3(1.0, 1.0, 1.0) - sampleMatteAlbedo * effectiveCloudBaseAlbedo, float3(0.22, 0.22, 0.22)));
            // Separate direct-sunlit reflected radiance (attenuated by regional cloud shadow) from blackbody thermal glow.
            const float3 reflectedDiffuseSkyRgb = sampleMatteAlbedo * diffuseSkyIrradianceRgb * iceBlinkAmplification;
            const float3 directAndThermalBounceRgb =
                sampleOutgoingRadiance * lerp(float3(directCloudShadowScale), float3(1.0),
                                              saturate(sampleOutgoingRadiance * 0.18)) *
                iceBlinkAmplification;
            const float3 totalTapUpwardRadianceRgb = max(directAndThermalBounceRgb, float3(0.0)) + reflectedDiffuseSkyRgb;
            const float tapWeight = diskWeights[tapIndex];
            accumulatedBounceRadianceRgb += totalTapUpwardRadianceRgb * tapWeight;
            accumulatedAlbedoLuminance += dot(sampleMatteAlbedo, float3(0.2126, 0.7152, 0.0722)) * tapWeight;
            validWeightSum += tapWeight;
        }
    }

    float3 resolvedBounceRadianceRgb = float3(0.0, 0.0, 0.0);
    float resolvedAlbedoLuminance = 0.16;
    if (validWeightSum > 1.0e-4) {
        const float inverseWeightSum = 1.0 / validWeightSum;
        resolvedBounceRadianceRgb = accumulatedBounceRadianceRgb * inverseWeightSum;
        resolvedAlbedoLuminance = accumulatedAlbedoLuminance * inverseWeightSum;
    } else {
        const float fallbackAmplification = 1.0 / max(1.0 - 0.18 * effectiveCloudBaseAlbedo, 0.25);
        resolvedBounceRadianceRgb =
            planetaryThermalFallbackRgb + diffuseSkyIrradianceRgb * (0.16 * fallbackAmplification);
    }

    // Add active glowing volcanic/fissure/impact plume emission into local upward bounce radiance.
    const uint activePlumeCount =
        min(uint(max(bakeUniforms.plumeCountClipmapAndPlanetRadius.x, 0.0) + 0.5), terrainBounceMaximumThermalPlumes);
    for (uint plumeIndex = 0u; plumeIndex < activePlumeCount; ++plumeIndex) {
        const float4 plumeCenterAndRadius = bakeUniforms.thermalPlumeChartCenterAndRadius[plumeIndex];
        const float2 deltaMeters = texelCenterChartMeters - plumeCenterAndRadius.xy;
        const float radiusMeters = max(plumeCenterAndRadius.z, texelSpacingMeters);
        const float normalizedDistanceSquared = dot(deltaMeters, deltaMeters) / (radiusMeters * radiusMeters);
        if (normalizedDistanceSquared < 9.0) {
            const float gaussianFalloff = exp(-normalizedDistanceSquared);
            resolvedBounceRadianceRgb += bakeUniforms.thermalPlumeEmissionRadiance[plumeIndex].rgb * gaussianFalloff;
        }
    }

    const float3 clampedBounceRadiance =
        clamp(resolvedBounceRadianceRgb, float3(0.0, 0.0, 0.0), float3(60000.0, 60000.0, 60000.0));
    terrainBounceRadianceOutput.Store(threadIdentifier.xy, float4(clampedBounceRadiance, saturate(resolvedAlbedoLuminance)));
}
