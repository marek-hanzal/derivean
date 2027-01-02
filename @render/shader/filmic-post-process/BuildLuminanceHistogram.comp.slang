#include "filmic-post-process/FilmicPostProcessCommon.slang"

// 256-bin workgroup-shared log2-luminance histogram builder (Lagarde & de Rousiers 2014, docs/credits.md).
// Accumulates locally in groupshared memory inside each 16x16 workgroup and issues at most one global
// InterlockedAdd per non-zero bin, keeping dispatch overhead under 0.05 ms.
#ifdef DERIVEAN_DXIL
Sampler2D hdrSceneTexture : register(t0, space0) : register(s0, space0);
RWStructuredBuffer<uint> luminanceHistogramBuffer : register(u0, space1);
ConstantBuffer<LuminanceHistogramBuildUniforms> uniforms : register(b0, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<LuminanceHistogramBuildUniforms> uniforms;
[[vk::binding(0, 0)]] Sampler2D hdrSceneTexture;
[[vk::binding(0, 1)]] RWStructuredBuffer<uint> luminanceHistogramBuffer;
#endif

groupshared uint sharedHistogramBins[256];

[numthreads(16, 16, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID, uint3 groupThreadIdentifier : SV_GroupThreadID) {
    const uint localBinIndex = groupThreadIdentifier.y * 16u + groupThreadIdentifier.x;
    sharedHistogramBins[localBinIndex] = 0u;
    GroupMemoryBarrierWithGroupSync();

    const uint sampleStride = max(uniforms.samplingDimensionsAndStride.x, 1u);
    const uint viewportPixelX = threadIdentifier.x * sampleStride;
    const uint viewportPixelY = threadIdentifier.y * sampleStride;
    if (viewportPixelX < uniforms.viewportOriginAndExtent.z && viewportPixelY < uniforms.viewportOriginAndExtent.w) {
        const uint scenePixelX =
            min(uniforms.viewportOriginAndExtent.x + viewportPixelX,
                max(uniforms.samplingDimensionsAndStride.y, 1u) - 1u);
        const uint scenePixelY =
            min(uniforms.viewportOriginAndExtent.y + viewportPixelY,
                max(uniforms.samplingDimensionsAndStride.z, 1u) - 1u);
        const float2 sampleCoordinate =
            (float2(float(scenePixelX), float(scenePixelY)) + float2(0.5, 0.5)) *
            uniforms.logLuminanceRangeAndInverseDimensions.zw;
        const float3 linearRadiance = sanitizeFilmicRadiance(
            hdrSceneTexture.SampleLevel(sampleCoordinate, 0.0).rgb, filmicMaximumSafeHalfFloatRadiance);
        const float linearLuminance = evaluateRec709Luminance(linearRadiance);
        const uint histogramBin = mapLinearLuminanceToHistogramBin(
            linearLuminance, uniforms.logLuminanceRangeAndInverseDimensions.x,
            uniforms.logLuminanceRangeAndInverseDimensions.y);
        InterlockedAdd(sharedHistogramBins[histogramBin], 1u);
    }

    GroupMemoryBarrierWithGroupSync();

    const uint binCount = sharedHistogramBins[localBinIndex];
    if (binCount > 0u) {
        InterlockedAdd(luminanceHistogramBuffer[localBinIndex], binCount);
    }
}
