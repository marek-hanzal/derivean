// Indirectly dispatched 2D bounding-rect-culled coalesced clear for the linear 64-bit Software Visibility Buffer
// (0 workgroups executed when softwareRasterizedMeshletCount == 0; outside [swMin..swMax] pixels perform zero DRAM
// writes). Stride-256 indexing guarantees contiguous 256-byte (2-cache-line) writes per SIMD32 wave with zero division.
#include "gpu-meshlets/GpuMeshletSoftwareRasterCommon.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer indirectDispatchCounters : register(t0, space0);
RWStructuredBuffer<uint2> softwareVisibilityBuffer : register(u0, space1);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b0, space2);
ConstantBuffer<GpuMeshletSoftwareRasterUniforms> rasterUniforms : register(b1, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
[[vk::binding(1, 2)]] ConstantBuffer<GpuMeshletSoftwareRasterUniforms> rasterUniforms;
[[vk::binding(0, 0)]] StructuredBuffer<uint> indirectDispatchCounters;
[[vk::binding(0, 1)]] RWStructuredBuffer<uint64_t> softwareVisibilityBuffer;
#endif

uint loadSoftwareClearBoundWord(uint wordOffset) {
#ifdef DERIVEAN_DXIL
    return indirectDispatchCounters.Load(wordOffset * 4u);
#else
    return indirectDispatchCounters[wordOffset];
#endif
}

[numthreads(256, 1, 1)]
[shader("compute")]
void computeMain(uint3 groupIdentifier : SV_GroupID, uint3 groupThreadIdentifier : SV_GroupThreadID) {
    const uint localRowIndex = groupIdentifier.y;
    const uint viewportHeightPixels = rasterUniforms.clearGridAndReserved.y;
    if (localRowIndex >= viewportHeightPixels) {
        return;
    }

    const uint targetWidthPixels = cameraFrame.targetAndViewportDimensions.x;
    const uint targetHeightPixels = cameraFrame.targetAndViewportDimensions.y;
    const uint viewportOriginX = cameraFrame.targetAndViewportDimensions.z;
    const uint viewportOriginY = cameraFrame.targetAndViewportDimensions.w;
    const uint viewportWidthPixels = cameraFrame.viewportExtentAndReserved.x;

    const uint pixelY = viewportOriginY + localRowIndex;
    const uint boundsMinimumY = loadSoftwareClearBoundWord(softwareRasterBoundsMinimumYWordOffset);
    const uint boundsMaximumY = loadSoftwareClearBoundWord(softwareRasterBoundsMaximumYWordOffset);
    if (pixelY >= targetHeightPixels || pixelY < boundsMinimumY || pixelY > boundsMaximumY) {
        return;
    }

    const uint boundsMinimumX = loadSoftwareClearBoundWord(softwareRasterBoundsMinimumXWordOffset);
    const uint boundsMaximumX = loadSoftwareClearBoundWord(softwareRasterBoundsMaximumXWordOffset);
    const uint groupColumnBase = groupIdentifier.x * 1024u;
    const uint groupStartPixelX = viewportOriginX + groupColumnBase;
    if (groupStartPixelX > boundsMaximumX || (groupStartPixelX + 1023u) < boundsMinimumX) {
        return;
    }

    const uint rowLinearBase = pixelY * targetWidthPixels + viewportOriginX;
    [unroll]
    for (uint laneOffset = 0u; laneOffset < 4u; ++laneOffset) {
        const uint localColumn = groupColumnBase + laneOffset * 256u + groupThreadIdentifier.x;
        const uint pixelX = viewportOriginX + localColumn;
        if (localColumn < viewportWidthPixels && pixelX < targetWidthPixels && pixelX >= boundsMinimumX &&
            pixelX <= boundsMaximumX) {
            const uint pixelLinearIndex = rowLinearBase + localColumn;
#ifdef DERIVEAN_DXIL
            softwareVisibilityBuffer[pixelLinearIndex] = uint2(0u, 0u);
#else
            softwareVisibilityBuffer[pixelLinearIndex] = 0ull;
#endif
        }
    }
}
