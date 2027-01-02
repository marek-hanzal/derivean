// Native-resolution Temporal Super-Resolution (TSR) resolve compute shader
// (portable Metal + DXIL sm_6_2 + SPIR-V 1.4).
// Accumulates jittered internal-resolution linear HDR samples into a native-resolution RGBA16F ping-pong
// history buffer using Blackman-Harris spatial reconstruction, 3x3 closest-foreground depth velocity dilation,
// 5-tap Catmull-Rom bicubic history resampling, Karis luminance tone-weighting, YCoCg 3x3 variance clipping,
// and disocclusion/velocity rejection with strict zero-NaN/Inf sanitization.
#include "temporal-super-resolution/TemporalSuperResolutionCommon.slang"
#include "world/OctahedralNormalEncoding.slang"

#ifdef DERIVEAN_DXIL
Sampler2D<half4> currentInternalSceneColorTexture : register(t0, space0) : register(s0, space0);
Sampler2D<half4> previousHistoryColorTexture : register(t1, space0) : register(s1, space0);
Sampler2D currentMotionAndDepthTexture : register(t2, space0) : register(s2, space0);
WTexture2D<half4> currentHistoryColorOutputTexture : register(u0, space1);
ConstantBuffer<TemporalResolveUniforms> resolveUniforms : register(b0, space2);
#else
// SDL Metal compute ABI binds uniforms first, then sampled textures before writable storage textures.
[[vk::binding(0, 2)]] ConstantBuffer<TemporalResolveUniforms> resolveUniforms;
[[vk::binding(0, 0)]] Sampler2D<half4> currentInternalSceneColorTexture;
[[vk::binding(1, 0)]] Sampler2D<half4> previousHistoryColorTexture;
[[vk::binding(2, 0)]] Sampler2D currentMotionAndDepthTexture;
[[vk::binding(0, 1)]] WTexture2D<half4> currentHistoryColorOutputTexture;
#endif

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint displayWidthPixels = resolveUniforms.displayViewportOriginAndExtent.z;
    const uint displayHeightPixels = resolveUniforms.displayViewportOriginAndExtent.w;
    if (threadIdentifier.x >= displayWidthPixels || threadIdentifier.y >= displayHeightPixels) {
        return;
    }

    const uint2 outputPixelCoordinate = resolveUniforms.displayViewportOriginAndExtent.xy + threadIdentifier.xy;
    const float2 nativeViewportCoordinate =
        (float2(threadIdentifier.xy) + float2(0.5, 0.5)) * resolveUniforms.inverseDisplayAndBackingSizes.xy;

    const int2 internalExtentPixels = int2(resolveUniforms.internalViewportOriginAndExtent.zw);
    const int2 maximumInternalPixel = max(internalExtentPixels - int2(1, 1), int2(0, 0));
    const float2 internalExtentFloat = float2(float(internalExtentPixels.x), float(internalExtentPixels.y));
    const float2 inverseBackingSize = resolveUniforms.inverseDisplayAndBackingSizes.zw;
    const float2 internalOriginFloat = float2(resolveUniforms.internalViewportOriginAndExtent.xy);

    // Project native pixel center into jittered internal pixel coordinates: a world point at unjittered
    // nativeViewportCoordinate was rasterized at nativeViewportCoordinate + jitterViewportCoordinate.
    const float2 jitteredInternalPosition =
        nativeViewportCoordinate * internalExtentFloat + resolveUniforms.jitterPixelsAndRenderScale.xy;
    const int2 baseInternalPixel = clamp(int2(floor(jitteredInternalPosition)), int2(0, 0), maximumInternalPixel);

    float3 weightedCurrentCompressedRgb = float3(0.0, 0.0, 0.0);
    float spatialWeightSum = 0.0;
    float maximumSpatialKernelWeight = 0.0;

    half3 neighborhoodMomentOneYCoCg = half3(0.0h, 0.0h, 0.0h);
    half3 neighborhoodMomentTwoYCoCg = half3(0.0h, 0.0h, 0.0h);
    half3 neighborhoodMinimumYCoCg = half3(32000.0h, 32000.0h, 32000.0h);
    half3 neighborhoodMaximumYCoCg = half3(-32000.0h, -32000.0h, -32000.0h);

    float closestEncodedDepth = temporalSuperResolutionSkyEncodedDepth + 1.0;
    float2 dilatedMotionVelocity = float2(0.0, 0.0);
    half dilatedDisocclusionConfidence = half(0.0h);
    const half maximumTemporalHalf = half(temporalSuperResolutionMaximumLinearRadiance);

    [unroll]
    for (int offsetY = -1; offsetY <= 1; ++offsetY) {
        [unroll]
        for (int offsetX = -1; offsetX <= 1; ++offsetX) {
            const int2 sampleInternalPixel = clamp(baseInternalPixel + int2(offsetX, offsetY),
                                                   int2(0, 0), maximumInternalPixel);
            const float2 sceneSampleCoordinate =
                (internalOriginFloat + float2(sampleInternalPixel) + float2(0.5, 0.5)) * inverseBackingSize;
            const half3 sampleLinearHalf = sanitizeHalfRadiance3(
                currentInternalSceneColorTexture.SampleLevel(sceneSampleCoordinate, 0.0).rgb, maximumTemporalHalf);
            const float3 sampleLinearRgb = float3(sampleLinearHalf);
            const float3 sampleCompressedRgb = sampleLinearRgb / (1.0 + computeTemporalLuminance(sampleLinearRgb));
            const half3 sampleYCoCgHalf = half3(convertLinearRgbToYCoCg(sampleCompressedRgb));

            neighborhoodMomentOneYCoCg += sampleYCoCgHalf;
            neighborhoodMomentTwoYCoCg += sampleYCoCgHalf * sampleYCoCgHalf;
            neighborhoodMinimumYCoCg = min(neighborhoodMinimumYCoCg, sampleYCoCgHalf);
            neighborhoodMaximumYCoCg = max(neighborhoodMaximumYCoCg, sampleYCoCgHalf);

            // Narrow Blackman-Harris / Gaussian spatial filter locks crisp sub-pixel detail into native history.
            const float2 sampleDelta = (float2(sampleInternalPixel) + float2(0.5, 0.5)) - jitteredInternalPosition;
            const float distanceSquared = dot(sampleDelta, sampleDelta);
            const float spatialKernelWeight = exp(-2.29 * distanceSquared);
            weightedCurrentCompressedRgb += sampleCompressedRgb * spatialKernelWeight;
            spatialWeightSum += spatialKernelWeight;
            maximumSpatialKernelWeight = max(maximumSpatialKernelWeight, spatialKernelWeight);

            // Karis (2014) 3x3 foreground-depth velocity dilation prevents silhouette smearing on moving edges.
            const float2 motionSampleCoordinate =
                (float2(sampleInternalPixel) + float2(0.5, 0.5)) * inverseBackingSize;
            const float4 motionAndDepthSample =
                currentMotionAndDepthTexture.SampleLevel(motionSampleCoordinate, 0.0);
            if (motionAndDepthSample.w < closestEncodedDepth) {
                closestEncodedDepth = motionAndDepthSample.w;
                dilatedMotionVelocity = motionAndDepthSample.xy;
                dilatedDisocclusionConfidence = half(saturate(motionAndDepthSample.z));
            }
        }
    }

    const float3 currentCompressedRgb = weightedCurrentCompressedRgb / max(spatialWeightSum, 1.0e-5);
    const float3 currentYCoCg = convertLinearRgbToYCoCg(currentCompressedRgb);
    const float3 currentLinearRgb = invertKarisLuminanceCompression(currentCompressedRgb);

    const bool historyValid = resolveUniforms.backingDimensionsAndFlags.z != 0u;
    const float2 previousNativeViewportCoordinate = nativeViewportCoordinate + dilatedMotionVelocity;
    const bool previousCoordinateInBounds =
        historyValid &&
        previousNativeViewportCoordinate.x >= 0.0 && previousNativeViewportCoordinate.x <= 1.0 &&
        previousNativeViewportCoordinate.y >= 0.0 && previousNativeViewportCoordinate.y <= 1.0;

    if (!previousCoordinateInBounds) {
        currentHistoryColorOutputTexture.Store(
            outputPixelCoordinate,
            half4(clampLinearRadianceToSafeHalf3(currentLinearRgb, temporalSuperResolutionMaximumLinearRadiance),
                  half(1.0h)));
        return;
    }

    const float2 displayExtentFloat = float2(float(displayWidthPixels), float(displayHeightPixels));
    const float2 backingTextureSize = float2(float(resolveUniforms.backingDimensionsAndFlags.x),
                                             float(resolveUniforms.backingDimensionsAndFlags.y));
    const float2 displayOriginCoordinate =
        float2(resolveUniforms.displayViewportOriginAndExtent.xy) * inverseBackingSize;
    const float2 displayExtentCoordinate = displayExtentFloat * inverseBackingSize;
    const float2 previousHistoryTextureCoordinate =
        displayOriginCoordinate + previousNativeViewportCoordinate * displayExtentCoordinate;

    const float4 previousHistorySample = sampleCatmullRomFiveTap(
        previousHistoryColorTexture, previousHistoryTextureCoordinate, backingTextureSize, inverseBackingSize,
        resolveUniforms.displayBoundsCenterCoordinates.xy, resolveUniforms.displayBoundsCenterCoordinates.zw);
    const float3 previousHistoryCompressedRgb = applyKarisLuminanceCompression(previousHistorySample.rgb);
    const float3 previousHistoryYCoCg = convertLinearRgbToYCoCg(previousHistoryCompressedRgb);

    // Salvi (2016) YCoCg variance clipping tightened smoothly under fast camera motion using fp16 moments & weights.
    const float velocityMagnitudePixels = length(dilatedMotionVelocity * displayExtentFloat);
    const half velocityRejectionFactor = half(smoothstep(0.5, 16.0, velocityMagnitudePixels));
    const half varianceGamma = lerp(half(1.25h), half(0.85h), velocityRejectionFactor);

    const half inverseNine = half(1.0 / 9.0);
    const half3 neighborhoodMeanYCoCg = neighborhoodMomentOneYCoCg * inverseNine;
    const half3 neighborhoodVarianceYCoCg =
        max(neighborhoodMomentTwoYCoCg * inverseNine - neighborhoodMeanYCoCg * neighborhoodMeanYCoCg,
            half3(0.0h, 0.0h, 0.0h));
    const half3 neighborhoodStandardDeviationYCoCg = sqrt(neighborhoodVarianceYCoCg);

    const float3 varianceBoxMinimumYCoCg =
        min(float3(max(neighborhoodMinimumYCoCg, neighborhoodMeanYCoCg - varianceGamma * neighborhoodStandardDeviationYCoCg)),
            currentYCoCg);
    const float3 varianceBoxMaximumYCoCg =
        max(float3(min(neighborhoodMaximumYCoCg, neighborhoodMeanYCoCg + varianceGamma * neighborhoodStandardDeviationYCoCg)),
            currentYCoCg);

    const float3 clippedHistoryYCoCg = clipHistoryToNeighborhoodBoxYCoCg(
        previousHistoryYCoCg, varianceBoxMinimumYCoCg, varianceBoxMaximumYCoCg);

    // Sub-pixel proximity and scale-aware accumulation weight in native fp16.
    const half renderScale = half(clamp(resolveUniforms.jitterPixelsAndRenderScale.z, 0.60, 1.00));
    const half effectiveHistorySampleCount =
        half(clamp(previousHistorySample.a, 0.0, 32.0)) * dilatedDisocclusionConfidence *
        (half(1.0h) - half(0.65h) * velocityRejectionFactor);
    const half spatialProximityWeight = lerp(half(0.55h), half(1.15h), half(saturate(maximumSpatialKernelWeight)));
    const half baseConvergenceBlend = half(1.0h) / (effectiveHistorySampleCount + half(1.0h));
    const half steadyStateBlendFloor = clamp(half(0.06h) + half(0.08h) * (renderScale * renderScale), half(0.06h), half(0.14h));
    const half currentSampleWeight = clamp(
        max(baseConvergenceBlend, steadyStateBlendFloor * spatialProximityWeight) +
            half(0.25h) * velocityRejectionFactor + (half(1.0h) - dilatedDisocclusionConfidence),
        half(0.05h), half(1.0h));

    const float3 resolvedYCoCg = lerp(clippedHistoryYCoCg, currentYCoCg, float(currentSampleWeight));
    const float3 resolvedCompressedRgb = convertYCoCgToLinearRgb(resolvedYCoCg);
    const float3 resolvedLinearRgb = invertKarisLuminanceCompression(resolvedCompressedRgb);
    const half nextAccumulatedSampleCount = min(effectiveHistorySampleCount + half(1.0h), half(16.0h));

    currentHistoryColorOutputTexture.Store(
        outputPixelCoordinate,
        half4(clampLinearRadianceToSafeHalf3(resolvedLinearRgb, temporalSuperResolutionMaximumLinearRadiance),
              nextAccumulatedSampleCount));
}
