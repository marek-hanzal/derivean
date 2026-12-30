// Half-resolution screen-space motion vector, disocclusion confidence, and closest linear depth compute pass
// over the unified Visibility Buffer depth (portable Metal + DXIL + SPIR-V).
// Outputs reusable RG16_FLOAT UV velocity, R8_UNORM history confidence, and R16_FLOAT linear depth for TAA
// disocclusion rejection and upcoming half-resolution temporal global illumination (#621).
#include "temporal-antialiasing/TemporalAntialiasingCommon.slang"

#ifdef DERIVEAN_DXIL
Sampler2D previousHalfResolutionLinearDepthTexture : register(t0, space0) : register(s0, space0);
Sampler2D postOpaqueDepthTexture : register(t1, space0) : register(s1, space0);
ByteAddressBuffer visibilityDepthBuffer : register(t2, space0);
WTexture2D<float2> motionVectorOutputTexture : register(u0, space1);
WTexture2D<float> disocclusionConfidenceOutputTexture : register(u1, space1);
WTexture2D<float> currentHalfResolutionLinearDepthOutputTexture : register(u2, space1);
ConstantBuffer<TemporalAntialiasingFrameUniforms> frameUniforms : register(b0, space2);
#else
// SDL Metal compute ABI binds uniforms first, then readonly storage buffers; sampled textures before writable textures.
ConstantBuffer<TemporalAntialiasingFrameUniforms> frameUniforms;
StructuredBuffer<uint> visibilityDepthBuffer;
Sampler2D previousHalfResolutionLinearDepthTexture;
Sampler2D postOpaqueDepthTexture;
WTexture2D<float2> motionVectorOutputTexture;
WTexture2D<float> disocclusionConfidenceOutputTexture;
WTexture2D<float> currentHalfResolutionLinearDepthOutputTexture;
#endif

float loadCombinedDeviceDepthAtPixel(uint2 pixelCoordinate) {
    const uint depthSourceFlags = frameUniforms.temporalFlagsAndCounters.z;
    if (depthSourceFlags == 0u) {
        return 0.0;
    }
    const uint targetWidth = max(frameUniforms.targetAndViewportDimensions.x, 1u);
    const uint targetHeight = max(frameUniforms.targetAndViewportDimensions.y, 1u);
    const uint2 clampedPixel = min(pixelCoordinate, uint2(targetWidth - 1u, targetHeight - 1u));
    float deviceDepth = 0.0;
    if ((depthSourceFlags & temporalDepthSourceVisibilityBufferBit) != 0u) {
        const uint linearIndex = clampedPixel.y * targetWidth + clampedPixel.x;
#ifdef DERIVEAN_DXIL
        const uint depthBits = visibilityDepthBuffer.Load(linearIndex * 4u);
#else
        const uint depthBits = visibilityDepthBuffer[linearIndex];
#endif
        deviceDepth = asfloat(depthBits);
    }
    if ((depthSourceFlags & temporalDepthSourcePostOpaqueTextureBit) != 0u) {
        const float2 pixelCoordinateNormalized =
            (float2(clampedPixel) + float2(0.5, 0.5)) *
            frameUniforms.subPixelJitterNormalizedDeviceAndInverseTargetSize.zw;
        deviceDepth = max(deviceDepth, postOpaqueDepthTexture.SampleLevel(pixelCoordinateNormalized, 0.0).r);
    }
    return deviceDepth;
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint halfWidth = frameUniforms.viewportAndHalfResolutionDimensions.z;
    const uint halfHeight = frameUniforms.viewportAndHalfResolutionDimensions.w;
    if (threadIdentifier.x >= halfWidth || threadIdentifier.y >= halfHeight) {
        return;
    }

    const uint2 targetMaximumPixel = max(frameUniforms.targetAndViewportDimensions.xy, uint2(1u, 1u)) - uint2(1u, 1u);
    const uint2 baseFullPixel = min(threadIdentifier.xy * 2u, targetMaximumPixel);
    const uint2 rightFullPixel = min(baseFullPixel + uint2(1u, 0u), targetMaximumPixel);
    const uint2 downFullPixel = min(baseFullPixel + uint2(0u, 1u), targetMaximumPixel);
    const uint2 diagonalFullPixel = min(baseFullPixel + uint2(1u, 1u), targetMaximumPixel);

    // Select foreground-closest (maximum reversed-Z) pixel in the 2x2 quad so thin silhouettes dilate cleanly.
    uint2 closestFullPixel = baseFullPixel;
    float closestDeviceDepth = loadCombinedDeviceDepthAtPixel(baseFullPixel);

    const float rightDepth = loadCombinedDeviceDepthAtPixel(rightFullPixel);
    if (rightDepth > closestDeviceDepth) {
        closestDeviceDepth = rightDepth;
        closestFullPixel = rightFullPixel;
    }
    const float downDepth = loadCombinedDeviceDepthAtPixel(downFullPixel);
    if (downDepth > closestDeviceDepth) {
        closestDeviceDepth = downDepth;
        closestFullPixel = downFullPixel;
    }
    const float diagonalDepth = loadCombinedDeviceDepthAtPixel(diagonalFullPixel);
    if (diagonalDepth > closestDeviceDepth) {
        closestDeviceDepth = diagonalDepth;
        closestFullPixel = diagonalFullPixel;
    }

    const uint2 viewportOrigin = frameUniforms.targetAndViewportDimensions.zw;
    const uint2 viewportExclusiveEnd = viewportOrigin + frameUniforms.viewportAndHalfResolutionDimensions.xy;
    const bool insideViewport = all(closestFullPixel >= viewportOrigin) && all(closestFullPixel < viewportExclusiveEnd);
    if (!insideViewport) {
        motionVectorOutputTexture.Store(threadIdentifier.xy, float2(0.0, 0.0));
        disocclusionConfidenceOutputTexture.Store(threadIdentifier.xy, 0.0);
        currentHalfResolutionLinearDepthOutputTexture.Store(threadIdentifier.xy, 0.0);
        return;
    }

    const TemporalMotionEvaluation motion =
        evaluateTemporalPixelMotion(closestFullPixel, closestDeviceDepth, frameUniforms);
    const float confidence =
        evaluateDepthDisocclusionConfidence(previousHalfResolutionLinearDepthTexture, motion, frameUniforms);

    float currentLinearDepthMeters = 0.0;
    if (closestDeviceDepth > 1.0e-7) {
        const float nearPlaneMeters = max(frameUniforms.viewLookAndNearPlaneMeters.w, 0.05);
        const float farPlaneMeters = max(frameUniforms.viewRightScaledAndFarPlaneMeters.w, 100.0);
        currentLinearDepthMeters = min(
            convertTemporalReversedZToLinearDepthMeters(closestDeviceDepth, nearPlaneMeters, farPlaneMeters),
            temporalMaximumHalfFloatLinearDepthMeters);
    }

    const float2 sanitizedVelocity =
        select(isfinite(motion.velocityTargetSpace), clamp(motion.velocityTargetSpace, float2(-2.0, -2.0), float2(2.0, 2.0)),
               float2(0.0, 0.0));
    motionVectorOutputTexture.Store(threadIdentifier.xy, sanitizedVelocity);
    disocclusionConfidenceOutputTexture.Store(threadIdentifier.xy, saturate(confidence));
    currentHalfResolutionLinearDepthOutputTexture.Store(threadIdentifier.xy, currentLinearDepthMeters);
}
