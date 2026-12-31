// Pass 0a (One-time FP32 Elevation + Structural Mask Bake): evaluates the 10x10 km FoldedSlabReliefField macro surface
// into a 2048x2048 R32_FLOAT elevation map (zero float16 quantization) and a 2048x2048 RGBA8_UNORM structural mask map.

#include "CatalogMacroLandscapeTypes.slang"

#ifdef DERIVEAN_DXIL
WTexture2D<float> macroElevationTexture : register(u0, space1);
WTexture2D<float4> macroMasksTexture : register(u1, space1);
ConstantBuffer<CatalogMacroLandscapeUniforms> macroUniforms : register(b0, space2);
#else
ConstantBuffer<CatalogMacroLandscapeUniforms> macroUniforms;
WTexture2D<float> macroElevationTexture;
WTexture2D<float4> macroMasksTexture;
#endif

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    if (threadIdentifier.x >= catalogMacroHeightfieldDimension ||
        threadIdentifier.y >= catalogMacroHeightfieldDimension) {
        return;
    }
    const float inverseSpanIndex = 1.0 / float(catalogMacroHeightfieldDimension - 1u);
    const float2 normalizedCoordinates = float2(float(threadIdentifier.x), float(threadIdentifier.y)) * inverseSpanIndex;
    const float2 domainHorizontalMeters = cacheNormalizedToDomainHorizontal(normalizedCoordinates);

    const uint reliefRegimeIndex = macroUniforms.shadingAndBudgetFlags.w;
    const FoldedSlabMacroSample macroSample = evaluateMacroReliefSurface(domainHorizontalMeters, reliefRegimeIndex);
    macroElevationTexture.Store(threadIdentifier.xy, macroSample.elevationMeters);
    macroMasksTexture.Store(threadIdentifier.xy, float4(
        macroSample.rockExposure,
        macroSample.structuralSharpness,
        macroSample.couloirIncisionMask,
        saturate((macroSample.dipTangent - 0.1) * 1.1)));
}
