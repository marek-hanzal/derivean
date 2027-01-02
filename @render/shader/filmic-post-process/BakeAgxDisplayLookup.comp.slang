#include "filmic-post-process/FilmicPostProcessCommon.slang"
#include "world/CameraDisplayTransform.slang"

// Pre-bakes the complete Troy Sobotka 16.5 EV AgX display transform (contrast curve + Punchy/Neutral look +
// outset matrix + 2.2 power + Rec.2020-to-sRGB + sRGB OETF gamma encoding) into a 32x32x32 RGBA16F 3D lookup
// texture indexed in log2-inset space. Storing perceptual sRGB eliminates pow(2.2) convexity error during trilinear
// hardware interpolation and lets FilmicComposite execute a single lookup + IGN dither per pixel.
#ifdef DERIVEAN_DXIL
WTexture3D<float4> displayLookupTexture : register(u0, space1);
ConstantBuffer<FilmicDisplayLookupBakeUniforms> uniforms : register(b0, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<FilmicDisplayLookupBakeUniforms> uniforms;
[[vk::binding(0, 1)]] WTexture3D<float4> displayLookupTexture;
#endif

[numthreads(8, 8, 8)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint lookupDimension = max(uniforms.lookupParameters.y, 2u);
    if (threadIdentifier.x >= lookupDimension || threadIdentifier.y >= lookupDimension ||
        threadIdentifier.z >= lookupDimension) {
        return;
    }
    const float inverseMaxIndex = 1.0 / float(lookupDimension - 1u);
    const float3 normalizedLogInsetCoordinate = float3(threadIdentifier) * inverseMaxIndex;
    const float3 displayLinearColor =
        evaluateAgxDisplayFromLogInset(normalizedLogInsetCoordinate, uniforms.lookupParameters.x);
    const float3 displaySrgbColor = encodeLinearToSrgb(displayLinearColor);
    displayLookupTexture.Store(threadIdentifier, float4(displaySrgbColor, 1.0));
}
