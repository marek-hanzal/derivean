#include "visibility-buffer/VisibilityBufferCommon.slang"

// Synchronizes hardware reversed-Z D32_FLOAT visibility depth into the portable RWStructuredBuffer<uint>
// visibilityDepthBuffer as asuint(max(depth, 0.0)) (exact monotonic ordering for IEEE-754 non-negative float32).
// Establishes the exact merge point where Phase 2 GPU Sparse SDF Raymarching and Phase 3 3D Surfels run.
#ifdef DERIVEAN_DXIL
Sampler2D hardwareVisibilityDepthTexture : register(t0, space0) : register(s0, space0);
RWStructuredBuffer<uint> visibilityDepthBuffer : register(u0, space1);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b0, space2);
#else
// SDL's Metal compute ABI binds uniforms first, then read-only buffers, then read-write buffers; textures separately.
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
RWStructuredBuffer<uint> visibilityDepthBuffer;
Sampler2D hardwareVisibilityDepthTexture;
#endif

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint targetWidthPixels = cameraFrame.targetAndViewportDimensions.x;
    const uint targetHeightPixels = cameraFrame.targetAndViewportDimensions.y;
    if (threadIdentifier.x >= targetWidthPixels || threadIdentifier.y >= targetHeightPixels) {
        return;
    }
    const uint viewportOriginX = cameraFrame.targetAndViewportDimensions.z;
    const uint viewportOriginY = cameraFrame.targetAndViewportDimensions.w;
    const uint viewportWidthPixels = cameraFrame.viewportExtentAndReserved.x;
    const uint viewportHeightPixels = cameraFrame.viewportExtentAndReserved.y;
    const uint pixelLinearIndex = threadIdentifier.y * targetWidthPixels + threadIdentifier.x;
    const bool insideActiveViewport =
        threadIdentifier.x >= viewportOriginX && threadIdentifier.y >= viewportOriginY &&
        threadIdentifier.x < (viewportOriginX + viewportWidthPixels) &&
        threadIdentifier.y < (viewportOriginY + viewportHeightPixels);
    if (!insideActiveViewport) {
        // Explicitly clear pixels outside the active DRS internal viewport to 0.0 (Reversed-Z far plane) so
        // downstream Hi-Z reduction mips straddling the DRS boundary remain 100% conservative with zero stale depth.
        visibilityDepthBuffer[pixelLinearIndex] = 0u;
        return;
    }
    const float2 sampleTextureCoordinates =
        (float2(threadIdentifier.xy) + float2(0.5, 0.5)) / float2(float(targetWidthPixels), float(targetHeightPixels));
    const float hardwareDepth = max(hardwareVisibilityDepthTexture.SampleLevel(sampleTextureCoordinates, 0.0).r, 0.0);
    visibilityDepthBuffer[pixelLinearIndex] = hardwareDepth > 0.0 ? asuint(hardwareDepth) : 0u;
}
