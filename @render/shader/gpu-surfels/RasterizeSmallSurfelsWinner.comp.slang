// Path A Subpass 2 of the portable 2-subpass 32-bit deterministic compute software rasterizer (<= 5.5 px surfels).
// Runs AFTER SDL_EndGPUComputePass barrier from Subpass 1. Re-evaluates the bitwise-identical analytical ellipsoid
// depth and writes max(surfelPoolIndex + 1u) into visibilitySurfelWinnerBuffer wherever depth matches (100% 1T == NT).
#include "gpu-surfels/GpuSurfelProjection.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer smallVisibleSurfelIndicesBuffer : register(t0, space0);
ByteAddressBuffer surfelPoolBuffer : register(t1, space0);
ByteAddressBuffer indirectAndCountersBuffer : register(t2, space0);
ByteAddressBuffer visibilityDepthBuffer : register(t3, space0);
ByteAddressBuffer brickSlotOriginBuffer : register(t4, space0);
RWStructuredBuffer<uint> visibilitySurfelWinnerBuffer : register(u0, space1);
ConstantBuffer<GpuSurfelFrameUniforms> frameUniforms : register(b0, space2);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b1, space2);
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms : register(b2, space2);
#else
ConstantBuffer<GpuSurfelFrameUniforms> frameUniforms;
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms;
StructuredBuffer<uint> smallVisibleSurfelIndicesBuffer;
StructuredBuffer<GpuSurfelRecord> surfelPoolBuffer;
StructuredBuffer<uint> indirectAndCountersBuffer;
StructuredBuffer<uint> visibilityDepthBuffer;
StructuredBuffer<float4> brickSlotOriginBuffer;
RWStructuredBuffer<uint> visibilitySurfelWinnerBuffer;
#endif

uint loadWinnerSmallSurfelIndex(uint visibleIndex) {
#ifdef DERIVEAN_DXIL
    return smallVisibleSurfelIndicesBuffer.Load(visibleIndex * 4u);
#else
    return smallVisibleSurfelIndicesBuffer[visibleIndex];
#endif
}

GpuSurfelRecord loadWinnerSmallSurfelRecord(uint surfelPoolIndex) {
#ifdef DERIVEAN_DXIL
    return surfelPoolBuffer.Load<GpuSurfelRecord>(surfelPoolIndex * gpuSurfelRecordByteStride);
#else
    return surfelPoolBuffer[surfelPoolIndex];
#endif
}

uint loadWinnerSmallSurfelCount() {
#ifdef DERIVEAN_DXIL
    return indirectAndCountersBuffer.Load(7u * 4u);
#else
    return indirectAndCountersBuffer[7u];
#endif
}

float4 loadWinnerSmallSurfelBrickOrigin(uint slotIndex) {
#ifdef DERIVEAN_DXIL
    return brickSlotOriginBuffer.Load<float4>(slotIndex * gpuSurfelBrickSlotOriginByteStride);
#else
    return brickSlotOriginBuffer[slotIndex];
#endif
}

uint loadCommittedVisibilityDepthBits(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return visibilityDepthBuffer.Load(pixelLinearIndex * 4u);
#else
    return visibilityDepthBuffer[pixelLinearIndex];
#endif
}

[numthreads(64, 1, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint visibleIndex = threadIdentifier.x;
    const uint smallSurfelCount = min(loadWinnerSmallSurfelCount(), gpuSurfelMaximumSmallVisibleCount);
    if (visibleIndex >= smallSurfelCount) {
        return;
    }

    const uint surfelPoolIndex = loadWinnerSmallSurfelIndex(visibleIndex);
    const UnpackedGpuSurfel surfel = unpackGpuSurfelRecordWithOrigin(
        loadWinnerSmallSurfelRecord(surfelPoolIndex), loadWinnerSmallSurfelBrickOrigin(surfelPoolIndex >> 6u));
    const EvaluatedSurfelProjection projection = evaluateSurfelScreenProjection(
        surfel, surfaceUniforms, cameraFrame, frameUniforms.observerChartAndElapsedSeconds.w, true);
    const SmallSurfelRasterBounds bounds = computeSmallSurfelRasterBounds(projection, cameraFrame);
    if (!bounds.valid) {
        return;
    }

    const uint winnerIdentifier = surfelPoolIndex + 1u;
    [loop]
    for (int pixelY = bounds.minimumPixelY; pixelY <= bounds.maximumPixelY; ++pixelY) {
        [loop]
        for (int pixelX = bounds.minimumPixelX; pixelX <= bounds.maximumPixelX; ++pixelX) {
            uint pixelLinearIndex = 0u;
            const uint candidateDepthBits = evaluateSmallSurfelPixelDepthAndLinearIndex(
                projection, bounds, cameraFrame, pixelX, pixelY, pixelLinearIndex);
            if (candidateDepthBits != 0u && candidateDepthBits == loadCommittedVisibilityDepthBits(pixelLinearIndex)) {
                uint previousWinnerIdentifier = 0u;
                InterlockedMax(visibilitySurfelWinnerBuffer[pixelLinearIndex], winnerIdentifier,
                               previousWinnerIdentifier);
                if (previousWinnerIdentifier == 0xFFFFFFFFu) {
                    break;
                }
            }
        }
    }
}
