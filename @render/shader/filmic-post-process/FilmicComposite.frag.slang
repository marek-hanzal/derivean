#include "filmic-post-process/FilmicPostProcessCommon.slang"
#include "world/CameraDisplayTransform.slang"

// Final filmic display resolve: combines GPU histogram-adapted exposure, energy-conserving Dual-Kawase bloom,
// wide-angle Spencer (1995) physical veiling glare, hardware-trilinear 32^3 AgX display lookup, and
// Interleaved Gradient Noise sub-bit sRGB dithering (see docs/credits.md).
#ifdef DERIVEAN_DXIL
ConstantBuffer<FilmicCompositeUniforms> uniforms : register(b0, space3);
Sampler2D<half4> hdrSceneTexture : register(t0, space2) : register(s0, space2);
Sampler2D<half4> bloomMipZeroTexture : register(t1, space2) : register(s1, space2);
Sampler2D<half4> veilingGlareMipTexture : register(t2, space2) : register(s2, space2);
Sampler3D<half4> agxDisplayLookupTexture : register(t3, space2) : register(s3, space2);
ByteAddressBuffer eyeAdaptationStateBuffer : register(t4, space2);
#else
[[vk::binding(0, 3)]] ConstantBuffer<FilmicCompositeUniforms> uniforms;
[[vk::binding(0, 2)]] Sampler2D<half4> hdrSceneTexture : register(t0, space2) : register(s0, space2);
[[vk::binding(1, 2)]] Sampler2D<half4> bloomMipZeroTexture : register(t1, space2) : register(s1, space2);
[[vk::binding(2, 2)]] Sampler2D<half4> veilingGlareMipTexture : register(t2, space2) : register(s2, space2);
[[vk::binding(3, 2)]] Sampler3D<half4> agxDisplayLookupTexture : register(t3, space2) : register(s3, space2);
[[vk::binding(4, 2)]] StructuredBuffer<EyeAdaptationStateRecord> eyeAdaptationStateBuffer;
#endif

float resolveCompositeExposureScale() {
    const float manualExposureScale =
        uniforms.bloomAndGlareParameters.z > 0.0 ? uniforms.bloomAndGlareParameters.z : 1.0;
    if (uniforms.normalizationAndFlags.z <= 0.5) {
        return manualExposureScale;
    }
#ifdef DERIVEAN_DXIL
    const float adaptedExposureScale = asfloat(eyeAdaptationStateBuffer.Load(0u));
#else
    const float adaptedExposureScale = eyeAdaptationStateBuffer[0u].adaptedExposureScale;
#endif
    return (isfinite(adaptedExposureScale) && adaptedExposureScale > 1.0e-4) ? adaptedExposureScale
                                                                             : manualExposureScale;
}

[shader("fragment")]
half4 fragmentMain(FullscreenTriangleVertexOutput input) : SV_Target {
    const float2 coordinate = clamp(input.textureCoordinate, uniforms.activeViewportCoordinateBounds.xy,
                                    uniforms.activeViewportCoordinateBounds.zw);
    const float exposureScale = resolveCompositeExposureScale();
    const half maximumSafeHalf = half(filmicMaximumSafeHalfFloatRadiance);
    const half3 rawSceneRadianceHalf =
        sanitizeHalfRadiance3(hdrSceneTexture.SampleLevel(coordinate, 0.0).rgb, maximumSafeHalf);
    const half3 exposedSceneRadianceHalf =
        sanitizeFilmicRadianceHalf(float3(rawSceneRadianceHalf) * exposureScale, filmicMaximumSafeHalfFloatRadiance);

    const half inverseBloomPyramidGain = half(1.0 / max(uniforms.bloomAndGlareParameters.w, 1.0));
    const half inverseVeilingGlareGain = half(1.0 / max(uniforms.normalizationAndFlags.x, 1.0));
    const half3 normalizedBloomRadianceHalf =
        sanitizeHalfRadiance3(bloomMipZeroTexture.SampleLevel(coordinate, 0.0).rgb, maximumSafeHalf) *
        inverseBloomPyramidGain;
    const half3 normalizedVeilingGlareRadianceHalf =
        sanitizeHalfRadiance3(veilingGlareMipTexture.SampleLevel(coordinate, 0.0).rgb, maximumSafeHalf) *
        inverseVeilingGlareGain;

    // Energy-conserving optical scatter redistribution in native fp16 wave math strictly on super-threshold HDR excess.
    const half bloomIntensity = half(clamp(uniforms.bloomAndGlareParameters.x, 0.0, 0.75));
    const half veilingGlareIntensity = half(clamp(uniforms.bloomAndGlareParameters.y, 0.0, 0.25));
    const half totalScatterFraction = min(bloomIntensity + veilingGlareIntensity, half(0.90h));
    const half3 localSuperThresholdExcessHalf =
        applyPhysicalBloomSoftKneeHalf(exposedSceneRadianceHalf, uniforms.thresholdAndKnee);
    const half3 attenuatedSceneHalf =
        max(exposedSceneRadianceHalf - localSuperThresholdExcessHalf * totalScatterFraction, half3(0.0h, 0.0h, 0.0h));
    const half3 combinedLinearRadianceHalf = min(
        attenuatedSceneHalf + normalizedBloomRadianceHalf * bloomIntensity +
            normalizedVeilingGlareRadianceHalf * veilingGlareIntensity,
        half3(maximumSafeHalf, maximumSafeHalf, maximumSafeHalf));

    const float lookupDimension = max(uniforms.normalizationAndFlags.y, 2.0);
    const float3 normalizedLogInsetCoordinate = evaluateAgxLogInsetCoordinate(float3(combinedLinearRadianceHalf));
    const float3 lookupSampleCoordinate =
        normalizedLogInsetCoordinate * ((lookupDimension - 1.0) / lookupDimension) + (0.5 / lookupDimension);
    const half3 encodedSrgbHalf = saturate(agxDisplayLookupTexture.SampleLevel(lookupSampleCoordinate, 0.0).rgb);
    const half centeredDitherOffset = half((evaluateInterleavedGradientNoise(input.clipPosition.xy) - 0.5) / 255.0);
    const half3 ditheredSrgbHalf =
        saturate(encodedSrgbHalf + half3(centeredDitherOffset, centeredDitherOffset, centeredDitherOffset));
    return half4(ditheredSrgbHalf, half(1.0h));
}
