// Synchronizes hardware reversed-Z D32_FLOAT visibility depth into RWStructuredBuffer<uint> visibilityDepthBuffer AND
// fuses zero-artifact Nanite-style Software Rasterizer visibility merge: whenever softwareDepthBits > hardwareDepthBits
// (strictly closer than hardware terrain, opaque fluid, and dynamic voxels), updates BOTH visibilityDepthBuffer and
// visibilityPayloadTexture with exact Channel 1 payload parity (Karis, Stubbe & Wihlidal, SIGGRAPH 2021).
#include "gpu-meshlets/GpuMeshletSoftwareRasterCommon.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"

#ifdef DERIVEAN_DXIL
Sampler2D hardwareVisibilityDepthTexture : register(t0, space0) : register(s0, space0);
ByteAddressBuffer softwareVisibilityBuffer : register(t1, space0);
ByteAddressBuffer softwareRasterIndirectCommands : register(t2, space0);
WTexture2D<uint2> visibilityPayloadTexture : register(u0, space1);
RWStructuredBuffer<uint> visibilityDepthBuffer : register(u1, space1);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b0, space2);
#else
// SDL's Metal compute ABI binds uniforms first, then read-only buffers, then read-write buffers; textures separately.
[[vk::binding(0, 2)]] ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
[[vk::binding(1, 0)]] StructuredBuffer<uint64_t> softwareVisibilityBuffer;
[[vk::binding(2, 0)]] StructuredBuffer<uint> softwareRasterIndirectCommands;
[[vk::binding(1, 1)]] RWStructuredBuffer<uint> visibilityDepthBuffer;
[[vk::binding(0, 0)]] Sampler2D hardwareVisibilityDepthTexture;
[[vk::binding(0, 1)]] WTexture2D<uint2> visibilityPayloadTexture;
#endif

uint loadSoftwareRasterMeshletCount(uint countWordOffset) {
#ifdef DERIVEAN_DXIL
    return softwareRasterIndirectCommands.Load(countWordOffset * 4u);
#else
    return softwareRasterIndirectCommands[countWordOffset];
#endif
}

void loadSoftwareVisibilityCandidate(uint pixelLinearIndex, out uint depthBitsOut, out uint meshletIndexOut,
                                     out uint triangleIndexOut) {
#ifdef DERIVEAN_DXIL
    const uint2 packedWords = softwareVisibilityBuffer.Load2(pixelLinearIndex * 8u);
    depthBitsOut = packedWords.y;
    unpackSoftwareVisibilityPayload(packedWords.x, meshletIndexOut, triangleIndexOut);
#else
    unpackSoftwareVisibilityEntry64(softwareVisibilityBuffer[pixelLinearIndex], depthBitsOut, meshletIndexOut,
                                    triangleIndexOut);
#endif
}

// 32x2 workgroup maps each Apple Silicon SIMD32 wave to 32 contiguous horizontal pixels (1 exact 128-byte cache line
// for visibilityDepthBuffer writes and 2 contiguous cache lines for softwareVisibilityBuffer reads).
[numthreads(32, 2, 1)]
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

    const float2 inverseTargetDimensions =
        float2(1.0 / float(targetWidthPixels), 1.0 / float(targetHeightPixels));
    const float2 sampleTextureCoordinates =
        fma(float2(threadIdentifier.xy), inverseTargetDimensions, 0.5 * inverseTargetDimensions);
    const float hardwareDepth = max(hardwareVisibilityDepthTexture.SampleLevel(sampleTextureCoordinates, 0.0).r, 0.0);
    uint finalDepthBits = hardwareDepth > 0.0 ? asuint(hardwareDepth) : 0u;

    const bool softwareMergeEnabled = cameraFrame.viewportExtentAndReserved.z != 0u;
    if (softwareMergeEnabled) {
        const uint softwareMeshletCount = loadSoftwareRasterMeshletCount(cameraFrame.viewportExtentAndReserved.w);
        if (softwareMeshletCount > 0u) {
            const uint boundsMinimumX = loadSoftwareRasterMeshletCount(softwareRasterBoundsMinimumXWordOffset);
            const uint boundsMinimumY = loadSoftwareRasterMeshletCount(softwareRasterBoundsMinimumYWordOffset);
            const uint boundsMaximumX = loadSoftwareRasterMeshletCount(softwareRasterBoundsMaximumXWordOffset);
            const uint boundsMaximumY = loadSoftwareRasterMeshletCount(softwareRasterBoundsMaximumYWordOffset);
            if (threadIdentifier.x >= boundsMinimumX && threadIdentifier.x <= boundsMaximumX &&
                threadIdentifier.y >= boundsMinimumY && threadIdentifier.y <= boundsMaximumY) {
                uint softwareDepthBits = 0u;
                uint softwareMeshletIndex = 0u;
                uint softwareTriangleIndex = 0u;
                loadSoftwareVisibilityCandidate(pixelLinearIndex, softwareDepthBits, softwareMeshletIndex,
                                                softwareTriangleIndex);
                if (softwareDepthBits > finalDepthBits) {
                    finalDepthBits = softwareDepthBits;
                    const uint packedHeader =
                        (visibilityChannelGpuTerrainMeshlet << visibilityChannelShiftBits) |
                        (softwareMeshletIndex & visibilityDrawIdentifierMask);
                    visibilityPayloadTexture.Store(threadIdentifier.xy, uint2(packedHeader, softwareTriangleIndex));
                }
            }
        }
    }

    visibilityDepthBuffer[pixelLinearIndex] = finalDepthBits;
}
