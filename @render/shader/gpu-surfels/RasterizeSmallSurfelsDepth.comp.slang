// Path A Subpass 1 of the portable 2-subpass 32-bit deterministic compute software rasterizer (<= 5.5 px surfels).
// Evaluates exact analytical ray-ellipsoid intersection with >= 0.85 px minimum raster radius and updates
// visibilityDepthBuffer via 32-bit InterlockedMax (zero uint64 atomics, zero 32-bit texture atomics).
#include "gpu-surfels/GpuSurfelProjection.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer smallVisibleSurfelIndicesBuffer : register(t0, space0);
ByteAddressBuffer surfelPoolBuffer : register(t1, space0);
ByteAddressBuffer indirectAndCountersBuffer : register(t2, space0);
ByteAddressBuffer brickSlotOriginBuffer : register(t3, space0);
RWStructuredBuffer<uint> visibilityDepthBuffer : register(u0, space1);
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
StructuredBuffer<float4> brickSlotOriginBuffer;
RWStructuredBuffer<uint> visibilityDepthBuffer;
#endif

uint loadSmallSurfelIndex(uint visibleIndex) {
#ifdef DERIVEAN_DXIL
    return smallVisibleSurfelIndicesBuffer.Load(visibleIndex * 4u);
#else
    return smallVisibleSurfelIndicesBuffer[visibleIndex];
#endif
}

GpuSurfelRecord loadSmallSurfelRecord(uint surfelPoolIndex) {
#ifdef DERIVEAN_DXIL
    return surfelPoolBuffer.Load<GpuSurfelRecord>(surfelPoolIndex * gpuSurfelRecordByteStride);
#else
    return surfelPoolBuffer[surfelPoolIndex];
#endif
}

float4 loadSmallSurfelBrickOrigin(uint slotIndex) {
#ifdef DERIVEAN_DXIL
    return brickSlotOriginBuffer.Load<float4>(slotIndex * gpuSurfelBrickSlotOriginByteStride);
#else
    return brickSlotOriginBuffer[slotIndex];
#endif
}

uint loadSmallSurfelCount() {
#ifdef DERIVEAN_DXIL
    return indirectAndCountersBuffer.Load(7u * 4u);
#else
    return indirectAndCountersBuffer[7u];
#endif
}

[numthreads(64, 1, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint visibleIndex = threadIdentifier.x;
    const uint smallSurfelCount = min(loadSmallSurfelCount(), gpuSurfelMaximumSmallVisibleCount);
    if (visibleIndex >= smallSurfelCount) {
        return;
    }

    const uint surfelPoolIndex = loadSmallSurfelIndex(visibleIndex);
    const UnpackedGpuSurfel surfel = unpackGpuSurfelRecordWithOrigin(
        loadSmallSurfelRecord(surfelPoolIndex), loadSmallSurfelBrickOrigin(surfelPoolIndex >> 6u));
    const EvaluatedSurfelProjection projection = evaluateSurfelScreenProjection(
        surfel, surfaceUniforms, cameraFrame, frameUniforms.observerChartAndElapsedSeconds.w, true);
    const SmallSurfelRasterBounds bounds = computeSmallSurfelRasterBounds(projection, cameraFrame);
    if (!bounds.valid) {
        return;
    }

    [loop]
    for (int pixelY = bounds.minimumPixelY; pixelY <= bounds.maximumPixelY; ++pixelY) {
        [loop]
        for (int pixelX = bounds.minimumPixelX; pixelX <= bounds.maximumPixelX; ++pixelX) {
            uint pixelLinearIndex = 0u;
            const uint candidateDepthBits = evaluateSmallSurfelPixelDepthAndLinearIndex(
                projection, bounds, cameraFrame, pixelX, pixelY, pixelLinearIndex);
            if (candidateDepthBits == 0u || candidateDepthBits <= visibilityDepthBuffer[pixelLinearIndex]) {
                continue;
            }
            uint previousDepthBits = 0u;
            InterlockedMax(visibilityDepthBuffer[pixelLinearIndex], candidateDepthBits, previousDepthBits);
            if (previousDepthBits == 0xFFFFFFFFu) {
                break;
            }
        }
    }
}
