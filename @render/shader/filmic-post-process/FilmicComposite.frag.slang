#include "filmic-post-process/FilmicPostProcessCommon.slang"
#include "world/CameraDisplayTransform.slang"

// Final filmic display resolve: combines GPU histogram-adapted exposure, energy-conserving Dual-Kawase bloom,
// wide-angle Spencer (1995) physical veiling glare, hardware-trilinear 32^3 AgX display lookup, and
// Interleaved Gradient Noise sub-bit sRGB dithering (see docs/credits.md).
#ifdef DERIVEAN_DXIL
ConstantBuffer<FilmicCompositeUniforms> uniforms : register(b0, space3);
Sampler2D hdrSceneTexture : register(t0, space2) : register(s0, space2);
Sampler2D bloomMipZeroTexture : register(t1, space2) : register(s1, space2);
Sampler2D veilingGlareMipTexture : register(t2, space2) : register(s2, space2);
Sampler3D agxDisplayLookupTexture : register(t3, space2) : register(s3, space2);
ByteAddressBuffer eyeAdaptationStateBuffer : register(t4, space2);
#else
[[vk::binding(0, 3)]] ConstantBuffer<FilmicCompositeUniforms> uniforms;
[[vk::binding(0, 2)]] Sampler2D hdrSceneTexture : register(t0, space2) : register(s0, space2);
[[vk::binding(1, 2)]] Sampler2D bloomMipZeroTexture : register(t1, space2) : register(s1, space2);
[[vk::binding(2, 2)]] Sampler2D veilingGlareMipTexture : register(t2, space2) : register(s2, space2);
[[vk::binding(3, 2)]] Sampler3D agxDisplayLookupTexture : register(t3, space2) : register(s3, space2);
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
float4 fragmentMain(FullscreenTriangleVertexOutput input) : SV_Target {
    const float2 coordinate = clamp(input.textureCoordinate, uniforms.activeViewportCoordinateBounds.xy,
                                    uniforms.activeViewportCoordinateBounds.zw);
    const float exposureScale = resolveCompositeExposureScale();
    const float3 rawSceneRadiance = sanitizeFilmicRadiance(hdrSceneTexture.SampleLevel(coordinate, 0.0).rgb,
                                                           filmicMaximumSafeHalfFloatRadiance);
    const float3 exposedSceneRadiance =
        sanitizeFilmicRadiance(rawSceneRadiance * exposureScale, filmicMaximumSafeHalfFloatRadiance);

    const float bloomPyramidGain = max(uniforms.bloomAndGlareParameters.w, 1.0);
    const float veilingGlareGain = max(uniforms.normalizationAndFlags.x, 1.0);
    const float3 normalizedBloomRadiance =
        sanitizeFilmicRadiance(bloomMipZeroTexture.SampleLevel(coordinate, 0.0).rgb,
                               filmicMaximumSafeHalfFloatRadiance) /
        bloomPyramidGain;
    const float3 normalizedVeilingGlareRadiance =
        sanitizeFilmicRadiance(veilingGlareMipTexture.SampleLevel(coordinate, 0.0).rgb,
                               filmicMaximumSafeHalfFloatRadiance) /
        veilingGlareGain;

    // Energy-conserving optical scatter redistribution strictly on super-threshold HDR excess:
    // preserves exact 0.0 perturbation on matte terrain below threshold while conserving integral radiance.
    const float bloomIntensity = clamp(uniforms.bloomAndGlareParameters.x, 0.0, 0.75);
    const float veilingGlareIntensity = clamp(uniforms.bloomAndGlareParameters.y, 0.0, 0.25);
    const float totalScatterFraction = min(bloomIntensity + veilingGlareIntensity, 0.90);
    const float3 localSuperThresholdExcess =
        applyPhysicalBloomSoftKnee(exposedSceneRadiance, uniforms.thresholdAndKnee);
    const float3 combinedLinearRadiance =
        max(exposedSceneRadiance - localSuperThresholdExcess * totalScatterFraction, float3(0.0, 0.0, 0.0)) +
        normalizedBloomRadiance * bloomIntensity + normalizedVeilingGlareRadiance * veilingGlareIntensity;

    const float lookupDimension = max(uniforms.normalizationAndFlags.y, 2.0);
    const float3 normalizedLogInsetCoordinate = evaluateAgxLogInsetCoordinate(combinedLinearRadiance);
    const float3 lookupSampleCoordinate =
        normalizedLogInsetCoordinate * ((lookupDimension - 1.0) / lookupDimension) + (0.5 / lookupDimension);
    const float3 encodedSrgb = saturate(agxDisplayLookupTexture.SampleLevel(lookupSampleCoordinate, 0.0).rgb);
    const float centeredDitherOffset = (evaluateInterleavedGradientNoise(input.clipPosition.xy) - 0.5) / 255.0;
    return float4(saturate(encodedSrgb + float3(centeredDitherOffset, centeredDitherOffset, centeredDitherOffset)), 1.0);
}
