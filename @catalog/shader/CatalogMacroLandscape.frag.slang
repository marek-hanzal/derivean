// Pure-geometry adaptive solid-terrain & bathymetry fragment shader for the 10x10 km macro landscape.
// Uses shared CatalogMacroLandscapeShading.slang (C2 cubic grazing shadow refinement, Clay Mode linear 0.42 matte
// grey, roughness 0.86, AgX). Standing water is rendered cleanly by the dedicated hardware Reverse-Z water pass.

#include "CatalogMacroLandscapeShading.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<CatalogMacroLandscapeUniforms> macroUniforms : register(b0, space3);
#else
ConstantBuffer<CatalogMacroLandscapeUniforms> macroUniforms;
#endif

[[vk::binding(0, 2)]] Sampler2D macroElevationTexture : register(t0, space2) : register(s0, space2);
[[vk::binding(1, 2)]] Sampler2D macroNormalOcclusionTexture : register(t1, space2) : register(s1, space2);
[[vk::binding(2, 2)]] Sampler2D macroSecondaryPhysicalMasksTexture : register(t2, space2) : register(s2, space2);

struct CatalogMacroLandscapeFragmentInput {
    float4 clipPosition : SV_Position;
    float2 domainHorizontalMeters : TEXCOORD0;
    float3 worldPositionMeters : TEXCOORD1;
    float macroElevationMeters : TEXCOORD2;
};

[shader("fragment")]
float4 fragmentMain(CatalogMacroLandscapeFragmentInput input) : SV_Target {
    const float3 cameraOriginMeters = macroUniforms.cameraOriginAndVerticalHalfTangent.xyz;
    const float3 viewOffsetMeters = cameraOriginMeters - input.worldPositionMeters;
    const float eyeDistanceMeters = max(length(viewOffsetMeters), 1.0);
    const float3 viewDirectionUnit = viewOffsetMeters / eyeDistanceMeters;

    const float viewportHeightPixels = max(macroUniforms.cameraUpUnitAndViewportHeightPixels.w, 240.0);
    const float pixelFootprintMeters =
        eyeDistanceMeters * (2.0 * macroUniforms.cameraOriginAndVerticalHalfTangent.w) / viewportHeightPixels;

    // Blend C2 4-tap cubic B-spline macro normal seamlessly into exact texel-centered bilinear across 1.6..2.4 m/px
    // (eliminates 4.88 m close-up grid creases while sustaining 100+ FPS at Retina 2880x1800).
    const float heightfieldDimension = float(catalogMacroHeightfieldDimension);
    const float2 normalizedCacheCoordinates = saturate(domainHorizontalToCacheNormalized(input.domainHorizontalMeters));
    const float2 texelCenteredCoordinates =
        (normalizedCacheCoordinates * (heightfieldDimension - 1.0) + float2(0.5, 0.5)) * (1.0 / heightfieldDimension);

    float4 normalAndOcclusion;
    if (pixelFootprintMeters <= 1.6) {
        normalAndOcclusion = sampleMacroAttributesCubic(macroNormalOcclusionTexture, input.domainHorizontalMeters);
    } else if (pixelFootprintMeters >= 2.4) {
        normalAndOcclusion = macroNormalOcclusionTexture.SampleLevel(texelCenteredCoordinates, 0.0);
    } else {
        const float cubicWeight = 1.0 - smoothstep(1.6, 2.4, pixelFootprintMeters);
        const float4 cubicAttributes =
            sampleMacroAttributesCubic(macroNormalOcclusionTexture, input.domainHorizontalMeters);
        const float4 bilinearAttributes = macroNormalOcclusionTexture.SampleLevel(texelCenteredCoordinates, 0.0);
        normalAndOcclusion = lerp(bilinearAttributes, cubicAttributes, cubicWeight);
    }

    const float rockExposure = saturate(normalAndOcclusion.z);
    const float macroAmbientOcclusion = saturate(normalAndOcclusion.w);
    const float normalHorizontalSquared = dot(normalAndOcclusion.xy, normalAndOcclusion.xy);
    const float macroNormalY = sqrt(max(1.0 - min(normalHorizontalSquared, 0.992), 0.008));
    const float macroSlopeEast = -normalAndOcclusion.x / macroNormalY;
    const float macroSlopeSouth = -normalAndOcclusion.y / macroNormalY;

    const float3 geometricNormalUnit = normalize(float3(-macroSlopeEast, 1.0, -macroSlopeSouth));
    const float centerElevationMeters = max(input.macroElevationMeters, 8.0);
    const float shadowVisibility = evaluateMacroDirectionalShadowVisibility(
        macroUniforms, macroElevationTexture, input.domainHorizontalMeters, centerElevationMeters,
        float2(macroSlopeEast, macroSlopeSouth), geometricNormalUnit, pixelFootprintMeters, false);
    const float combinedAmbientOcclusion = clamp(macroAmbientOcclusion, 0.24, 1.0);

    const bool clayModeEnabled = macroUniforms.skyZenithIrradianceAndClayEnabled.w > 0.5;
    float3 linearAlbedo = float3(0.42, 0.42, 0.42);
    float surfaceRoughness = 0.86;
    if (!clayModeEnabled) {
        const float4 secondaryPhysicalMasks =
            macroSecondaryPhysicalMasksTexture.SampleLevel(texelCenteredCoordinates, 0.0);
        const float aeolianSandMask = saturate(secondaryPhysicalMasks.g);
        const uint reliefRegimeIndex = macroUniforms.shadingAndBudgetFlags.w;
        float strataPhase = 0.5;
        evaluateCleanStructuralBeddingMeters(input.domainHorizontalMeters, centerElevationMeters, rockExposure,
                                             resolveMacroRegimeDipTangent(reliefRegimeIndex), reliefRegimeIndex,
                                             pixelFootprintMeters, strataPhase);
        const float3 rockSlabAlbedo = lerp(float3(0.25, 0.24, 0.23), float3(0.34, 0.32, 0.295), strataPhase);
        const float3 talusApronAlbedo = float3(0.31, 0.295, 0.275);
        linearAlbedo = lerp(talusApronAlbedo, rockSlabAlbedo, rockExposure);
        linearAlbedo = lerp(linearAlbedo, float3(0.56, 0.48, 0.36), aeolianSandMask * 0.82);
        const float highFlatFrost =
            smoothstep(1680.0, 2040.0, centerElevationMeters) * smoothstep(0.62, 0.84, geometricNormalUnit.y);
        linearAlbedo = lerp(linearAlbedo, float3(0.66, 0.68, 0.72), highFlatFrost * 0.65);
        surfaceRoughness = lerp(0.88, 0.80, rockExposure);
    }

    const float3 displayColor = shadeMacroSurfaceDisplayColor(
        macroUniforms, linearAlbedo, surfaceRoughness, 1.0, geometricNormalUnit, viewDirectionUnit, shadowVisibility,
        combinedAmbientOcclusion, centerElevationMeters, eyeDistanceMeters, input.clipPosition.xy);
    return float4(displayColor, 1.0);
}
