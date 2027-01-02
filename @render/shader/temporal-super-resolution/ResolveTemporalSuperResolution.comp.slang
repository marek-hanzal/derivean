// Native-resolution Temporal Super-Resolution (TSR) resolve compute shader
// (portable Metal + DXIL sm_6_2 + SPIR-V 1.4).
// Accumulates jittered internal-resolution linear HDR samples into a native-resolution RGBA16F ping-pong
// history buffer using Blackman-Harris spatial reconstruction, 3x3 closest-foreground depth velocity dilation,
// 5-tap Catmull-Rom bicubic history resampling, Karis luminance tone-weighting, YCoCg 3x3 variance clipping,
// and disocclusion/velocity rejection with strict zero-NaN/Inf sanitization.
#include "temporal-super-resolution/TemporalSuperResolutionCommon.slang"

#ifdef DERIVEAN_DXIL
Sampler2D currentInternalSceneColorTexture : register(t0, space0) : register(s0, space0);
Sampler2D previousHistoryColorTexture : register(t1, space0) : register(s1, space0);
Sampler2D currentMotionAndDepthTexture : register(t2, space0) : register(s2, space0);
WTexture2D<float4> currentHistoryColorOutputTexture : register(u0, space1);
ConstantBuffer<TemporalResolveUniforms> resolveUniforms : register(b0, space2);
#else
// SDL Metal compute ABI binds uniforms first, then sampled textures before writable storage textures.
[[vk::binding(0, 2)]] ConstantBuffer<TemporalResolveUniforms> resolveUniforms;
[[vk::binding(0, 0)]] Sampler2D currentInternalSceneColorTexture;
[[vk::binding(1, 0)]] Sampler2D previousHistoryColorTexture;
[[vk::binding(2, 0)]] Sampler2D currentMotionAndDepthTexture;
[[vk::binding(0, 1)]] WTexture2D<float4> currentHistoryColorOutputTexture;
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

    float3 neighborhoodMomentOneYCoCg = float3(0.0, 0.0, 0.0);
    float3 neighborhoodMomentTwoYCoCg = float3(0.0, 0.0, 0.0);
    float3 neighborhoodMinimumYCoCg = float3(1.0e9, 1.0e9, 1.0e9);
    float3 neighborhoodMaximumYCoCg = float3(-1.0e9, -1.0e9, -1.0e9);

    float closestEncodedDepth = temporalSuperResolutionSkyEncodedDepth + 1.0;
    float2 dilatedMotionVelocity = float2(0.0, 0.0);
    float dilatedDisocclusionConfidence = 0.0;

    [unroll]
    for (int offsetY = -1; offsetY <= 1; ++offsetY) {
        [unroll]
        for (int offsetX = -1; offsetX <= 1; ++offsetX) {
            const int2 sampleInternalPixel = clamp(baseInternalPixel + int2(offsetX, offsetY),
                                                   int2(0, 0), maximumInternalPixel);
            const float2 sceneSampleCoordinate =
                (internalOriginFloat + float2(sampleInternalPixel) + float2(0.5, 0.5)) * inverseBackingSize;
            const float3 sampleLinearRgb =
                sanitizeTemporalLinearRadiance(currentInternalSceneColorTexture.SampleLevel(sceneSampleCoordinate, 0.0).rgb);
            const float3 sampleCompressedRgb = applyKarisLuminanceCompression(sampleLinearRgb);
            const float3 sampleYCoCg = convertLinearRgbToYCoCg(sampleCompressedRgb);

            neighborhoodMomentOneYCoCg += sampleYCoCg;
            neighborhoodMomentTwoYCoCg += sampleYCoCg * sampleYCoCg;
            neighborhoodMinimumYCoCg = min(neighborhoodMinimumYCoCg, sampleYCoCg);
            neighborhoodMaximumYCoCg = max(neighborhoodMaximumYCoCg, sampleYCoCg);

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
                dilatedDisocclusionConfidence = saturate(motionAndDepthSample.z);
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
        currentHistoryColorOutputTexture.Store(outputPixelCoordinate, float4(currentLinearRgb, 1.0));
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

    // Salvi (2016) YCoCg variance clipping tightened smoothly under fast camera motion.
    const float velocityMagnitudePixels = length(dilatedMotionVelocity * displayExtentFloat);
    const float velocityRejectionFactor = smoothstep(0.5, 16.0, velocityMagnitudePixels);
    const float varianceGamma = lerp(1.25, 0.85, velocityRejectionFactor);

    const float3 neighborhoodMeanYCoCg = neighborhoodMomentOneYCoCg * (1.0 / 9.0);
    const float3 neighborhoodVarianceYCoCg =
        max(neighborhoodMomentTwoYCoCg * (1.0 / 9.0) - neighborhoodMeanYCoCg * neighborhoodMeanYCoCg,
            float3(0.0, 0.0, 0.0));
    const float3 neighborhoodStandardDeviationYCoCg = sqrt(neighborhoodVarianceYCoCg);

    const float3 varianceBoxMinimumYCoCg =
        min(max(neighborhoodMinimumYCoCg, neighborhoodMeanYCoCg - varianceGamma * neighborhoodStandardDeviationYCoCg),
            currentYCoCg);
    const float3 varianceBoxMaximumYCoCg =
        max(min(neighborhoodMaximumYCoCg, neighborhoodMeanYCoCg + varianceGamma * neighborhoodStandardDeviationYCoCg),
            currentYCoCg);

    const float3 clippedHistoryYCoCg = clipHistoryToNeighborhoodBoxYCoCg(
        previousHistoryYCoCg, varianceBoxMinimumYCoCg, varianceBoxMaximumYCoCg);

    // Sub-pixel proximity and scale-aware accumulation weight: dead-center Halton hits converge faster while
    // lower render scales preserve longer native history horizons to resolve sub-pixel detail.
    const float renderScale = clamp(resolveUniforms.jitterPixelsAndRenderScale.z, 0.60, 1.00);
    const float effectiveHistorySampleCount =
        previousHistorySample.a * dilatedDisocclusionConfidence * (1.0 - 0.65 * velocityRejectionFactor);
    const float spatialProximityWeight = lerp(0.55, 1.15, saturate(maximumSpatialKernelWeight));
    const float baseConvergenceBlend = 1.0 / (effectiveHistorySampleCount + 1.0);
    const float steadyStateBlendFloor = clamp(0.06 + 0.08 * (renderScale * renderScale), 0.06, 0.14);
    const float currentSampleWeight = clamp(
        max(baseConvergenceBlend, steadyStateBlendFloor * spatialProximityWeight) +
            0.25 * velocityRejectionFactor + (1.0 - dilatedDisocclusionConfidence),
        0.05, 1.0);

    const float3 resolvedYCoCg = lerp(clippedHistoryYCoCg, currentYCoCg, currentSampleWeight);
    const float3 resolvedCompressedRgb = convertYCoCgToLinearRgb(resolvedYCoCg);
    const float3 resolvedLinearRgb = invertKarisLuminanceCompression(resolvedCompressedRgb);
    const float nextAccumulatedSampleCount = min(effectiveHistorySampleCount + 1.0, 16.0);

    currentHistoryColorOutputTexture.Store(outputPixelCoordinate,
                                           float4(resolvedLinearRgb, nextAccumulatedSampleCount));
}
