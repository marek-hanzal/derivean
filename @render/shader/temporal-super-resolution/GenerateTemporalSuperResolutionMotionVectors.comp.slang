// Internal-resolution camera reprojection motion-vector and temporal depth-disocclusion compute pass
// (portable Metal + DXIL sm_6_2 + SPIR-V 1.4).
// Analytically evaluates previousUnjitteredViewProjection * inverseCurrentUnjitteredViewProjection from
// Reversed-Z hardware depth with exact rotational reprojection for infinite sky pixels and zero float32
// near/far matrix-inversion cancellation.
#include "temporal-super-resolution/TemporalSuperResolutionCommon.slang"

#ifdef DERIVEAN_DXIL
Sampler2D<float> currentHardwareDepthTexture : register(t0, space0) : register(s0, space0);
Sampler2D previousMotionAndDepthTexture : register(t1, space0) : register(s1, space0);
WTexture2D<float4> currentMotionAndDepthOutputTexture : register(u0, space1);
ConstantBuffer<TemporalMotionVectorUniforms> motionUniforms : register(b0, space2);
#else
// SDL Metal compute ABI binds uniforms first, then sampled textures before writable storage textures.
[[vk::binding(0, 2)]] ConstantBuffer<TemporalMotionVectorUniforms> motionUniforms;
[[vk::binding(0, 0)]] Sampler2D<float> currentHardwareDepthTexture;
[[vk::binding(1, 0)]] Sampler2D previousMotionAndDepthTexture;
[[vk::binding(0, 1)]] WTexture2D<float4> currentMotionAndDepthOutputTexture;
#endif

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint internalWidthPixels = motionUniforms.internalViewportOriginAndExtent.z;
    const uint internalHeightPixels = motionUniforms.internalViewportOriginAndExtent.w;
    if (threadIdentifier.x >= internalWidthPixels || threadIdentifier.y >= internalHeightPixels) {
        return;
    }

    const uint2 depthPixelCoordinate = threadIdentifier.xy + motionUniforms.internalViewportOriginAndExtent.xy;
    const float2 depthSampleCoordinate =
        (float2(depthPixelCoordinate) + float2(0.5, 0.5)) * motionUniforms.inverseInternalAndBackingSizes.zw;
    const float deviceDepth = max(currentHardwareDepthTexture.SampleLevel(depthSampleCoordinate, 0.0), 0.0);

    const float2 viewportCoordinate =
        (float2(threadIdentifier.xy) + float2(0.5, 0.5)) * motionUniforms.inverseInternalAndBackingSizes.xy;
    const float2 unjitteredViewportCoordinate =
        viewportCoordinate - motionUniforms.jitterNormalizedDeviceAndViewportCoordinates.zw;
    const float unjitteredNormalizedDeviceX =
        (viewportCoordinate.x * 2.0 - 1.0) - motionUniforms.jitterNormalizedDeviceAndViewportCoordinates.x;
    const float unjitteredNormalizedDeviceY =
        (1.0 - viewportCoordinate.y * 2.0) - motionUniforms.jitterNormalizedDeviceAndViewportCoordinates.y;

    const float3 eyeRelativeRay =
        motionUniforms.unjitteredViewLookAndNearPlaneMeters.xyz +
        motionUniforms.viewRightScaledAndFarPlaneMeters.xyz * unjitteredNormalizedDeviceX +
        motionUniforms.viewUpScaledAndReserved.xyz * unjitteredNormalizedDeviceY;

    const bool historyValid = motionUniforms.cameraDisplacementProjectedMetersAndHistoryFlag.w > 0.5;
    const float2 previousInternalExtentCoordinates = motionUniforms.previousInternalOriginAndExtentCoordinates.zw;
    const float2 inverseBackingSize = motionUniforms.inverseInternalAndBackingSizes.zw;
    const float2 previousMinimumCenterCoordinate = 0.5 * inverseBackingSize;
    const float2 previousMaximumCenterCoordinate =
        max(previousInternalExtentCoordinates - 0.5 * inverseBackingSize, previousMinimumCenterCoordinate);

    const bool isSkyPixel = deviceDepth <= 0.0;
    float currentEncodedLinearDepth = temporalSuperResolutionSkyEncodedDepth;
    float expectedPreviousEncodedDepth = temporalSuperResolutionSkyEncodedDepth;
    float4 previousClipPosition = float4(0.0, 0.0, 0.0, 0.0);

    if (isSkyPixel) {
        // Sky / far background: zero translational parallax, pure rotational camera reprojection.
        previousClipPosition = mul(motionUniforms.previousUnjitteredViewProjection, float4(eyeRelativeRay, 0.0));
    } else {
        const float nearPlaneMeters = motionUniforms.unjitteredViewLookAndNearPlaneMeters.w;
        const float farPlaneMeters = motionUniforms.viewRightScaledAndFarPlaneMeters.w;
        const float linearViewDepthMeters = (nearPlaneMeters * farPlaneMeters) /
                                            max(nearPlaneMeters + deviceDepth * (farPlaneMeters - nearPlaneMeters), 1.0e-7);
        currentEncodedLinearDepth = log2(max(linearViewDepthMeters, 0.125) + 1.0);

        const float3 currentEyeRelativePositionMeters = eyeRelativeRay * linearViewDepthMeters;
        const float3 previousEyeRelativePositionMeters =
            currentEyeRelativePositionMeters + motionUniforms.cameraDisplacementProjectedMetersAndHistoryFlag.xyz;
        previousClipPosition =
            mul(motionUniforms.previousUnjitteredViewProjection, float4(previousEyeRelativePositionMeters, 1.0));
        const float expectedPreviousLinearDepthMeters =
            max(dot(previousEyeRelativePositionMeters, motionUniforms.previousCameraLookUnitAndReserved.xyz), 0.125);
        expectedPreviousEncodedDepth = log2(expectedPreviousLinearDepthMeters + 1.0);
    }

    float2 motionViewportVelocity = float2(0.0, 0.0);
    float disocclusionConfidence = 0.0;
    if (previousClipPosition.w > 1.0e-5) {
        const float2 previousNormalizedDevice = previousClipPosition.xy / previousClipPosition.w;
        const float2 previousViewportCoordinate =
            float2(0.5 * previousNormalizedDevice.x + 0.5, 0.5 - 0.5 * previousNormalizedDevice.y);
        motionViewportVelocity = previousViewportCoordinate - unjitteredViewportCoordinate;
        const bool insidePreviousViewport =
            historyValid &&
            previousViewportCoordinate.x >= 0.0 && previousViewportCoordinate.x <= 1.0 &&
            previousViewportCoordinate.y >= 0.0 && previousViewportCoordinate.y <= 1.0;
        if (insidePreviousViewport) {
            const float2 previousDepthSampleCoordinate = clamp(
                previousViewportCoordinate * previousInternalExtentCoordinates,
                previousMinimumCenterCoordinate, previousMaximumCenterCoordinate);
            const float previousEncodedDepth =
                previousMotionAndDepthTexture.SampleLevel(previousDepthSampleCoordinate, 0.0).w;
            if (isSkyPixel) {
                disocclusionConfidence = previousEncodedDepth >= 60000.0 ? 1.0 : 0.0;
            } else if (previousEncodedDepth < 60000.0) {
                const float relativeLogDepthDifference = abs(previousEncodedDepth - expectedPreviousEncodedDepth);
                disocclusionConfidence = 1.0 - smoothstep(0.12, 0.35, relativeLogDepthDifference);
            }
        }
    }

    const float2 sanitizedVelocity = float2(
        isfinite(motionViewportVelocity.x) ? clamp(motionViewportVelocity.x, -2.0, 2.0) : 0.0,
        isfinite(motionViewportVelocity.y) ? clamp(motionViewportVelocity.y, -2.0, 2.0) : 0.0
    );
    const float sanitizedConfidence = isfinite(disocclusionConfidence) ? saturate(disocclusionConfidence) : 0.0;
    const float sanitizedEncodedDepth =
        isfinite(currentEncodedLinearDepth) ? clamp(currentEncodedLinearDepth, 0.0, temporalSuperResolutionSkyEncodedDepth)
                                            : temporalSuperResolutionSkyEncodedDepth;
    currentMotionAndDepthOutputTexture.Store(
        threadIdentifier.xy, float4(sanitizedVelocity, sanitizedConfidence, sanitizedEncodedDepth));
}
