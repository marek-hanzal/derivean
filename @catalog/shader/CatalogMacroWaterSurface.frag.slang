// Dedicated smooth continuous water-surface fragment shader tested against hardware Reverse-Z D32_FLOAT terrain depth
// (GREATER_OR_EQUAL, depth write disabled, alpha blending enabled).
// Delivers sub-pixel exact shorelines with ZERO sawtooth teeth, exact terrain-cast shadows onto water, and seamless
// shallow-water depth absorption across sandy spits and gentle beaches (zero artificial dark rim lines).

#include "CatalogMacroLandscapeShading.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<CatalogMacroLandscapeUniforms> macroUniforms : register(b0, space3);
#else
ConstantBuffer<CatalogMacroLandscapeUniforms> macroUniforms;
#endif

[[vk::binding(0, 2)]] Sampler2D macroElevationTexture : register(t0, space2) : register(s0, space2);
[[vk::binding(1, 2)]] Sampler2D macroNormalOcclusionTexture : register(t1, space2) : register(s1, space2);

struct CatalogMacroWaterSurfaceFragmentInput {
    float4 clipPosition : SV_Position;
    float2 domainHorizontalMeters : TEXCOORD0;
    float3 worldPositionMeters : TEXCOORD1;
    float waterSurfaceElevationMeters : TEXCOORD2;
};

[shader("fragment")]
float4 fragmentMain(CatalogMacroWaterSurfaceFragmentInput input) : SV_Target {
    const float3 cameraOriginMeters = macroUniforms.cameraOriginAndVerticalHalfTangent.xyz;
    const float3 viewOffsetMeters = cameraOriginMeters - input.worldPositionMeters;
    const float eyeDistanceMeters = max(length(viewOffsetMeters), 1.0);
    const float3 viewDirectionUnit = viewOffsetMeters / eyeDistanceMeters;

    const float viewportHeightPixels = max(macroUniforms.cameraUpUnitAndViewportHeightPixels.w, 240.0);
    const float pixelFootprintMeters =
        eyeDistanceMeters * (2.0 * macroUniforms.cameraOriginAndVerticalHalfTangent.w) / viewportHeightPixels;

    // Match the terrain vertex shader's exact bilinear/cubic height reconstruction near close-up shorelines while
    // avoiding `discard` so hardware Early-Z rejects 100% of water fragments occluded by dry terrain before shading!
    const float bilinearTerrainMeters =
        sampleMacroElevationFp32Bilinear(macroElevationTexture, input.domainHorizontalMeters);
    const float cubicWeight = 1.0 - smoothstep(1800.0, 2400.0, eyeDistanceMeters);
    const float terrainElevationMeters =
        (cubicWeight > 0.001 && abs(input.waterSurfaceElevationMeters - bilinearTerrainMeters) < 12.0)
            ? lerp(bilinearTerrainMeters,
                   sampleMacroElevationFp32Cubic(macroElevationTexture, input.domainHorizontalMeters), cubicWeight)
            : bilinearTerrainMeters;
    const float waterDepthMeters = max(input.waterSurfaceElevationMeters - terrainElevationMeters, 0.0);
    const float shallowWaterAlpha = smoothstep(0.0, 1.8, waterDepthMeters);
    if (shallowWaterAlpha <= 1.0e-4) {
        return float4(0.0, 0.0, 0.0, 0.0);
    }

    const float heightfieldDimension = float(catalogMacroHeightfieldDimension);
    const float2 normalizedCacheCoordinates = saturate(domainHorizontalToCacheNormalized(input.domainHorizontalMeters));
    const float2 texelCenteredCoordinates =
        (normalizedCacheCoordinates * (heightfieldDimension - 1.0) + float2(0.5, 0.5)) * (1.0 / heightfieldDimension);
    const float terrainAmbientOcclusion =
        saturate(macroNormalOcclusionTexture.SampleLevel(texelCenteredCoordinates, 0.0).w);
    const float waterAmbientOcclusion =
        lerp(clamp(terrainAmbientOcclusion, 0.44, 1.0), 1.0, smoothstep(0.0, 14.0, waterDepthMeters));

    const float3 waterNormalUnit = float3(0.0, 1.0, 0.0);
    const float shadowVisibility = evaluateMacroDirectionalShadowVisibility(
        macroUniforms, macroElevationTexture, input.domainHorizontalMeters, input.waterSurfaceElevationMeters,
        float2(0.0, 0.0), waterNormalUnit, pixelFootprintMeters, true);

    const bool clayModeEnabled = macroUniforms.skyZenithIrradianceAndClayEnabled.w > 0.5;
    const float depthToneFactor = smoothstep(0.35, 18.0, waterDepthMeters);
    const float3 waterAlbedo = clayModeEnabled
                                   ? lerp(float3(0.205, 0.245, 0.295), float3(0.095, 0.125, 0.175), depthToneFactor)
                                   : lerp(float3(0.145, 0.265, 0.305), float3(0.050, 0.110, 0.170), depthToneFactor);
    const float waterRoughness = clayModeEnabled ? 0.42 : 0.18;
    const float waterSpecularWeight = clayModeEnabled ? 0.24 : 0.65;

    const float3 displayColor = shadeMacroSurfaceDisplayColor(
        macroUniforms, waterAlbedo, waterRoughness, waterSpecularWeight, waterNormalUnit, viewDirectionUnit,
        shadowVisibility, waterAmbientOcclusion, input.waterSurfaceElevationMeters, eyeDistanceMeters,
        input.clipPosition.xy);
    return float4(displayColor, shallowWaterAlpha);
}
