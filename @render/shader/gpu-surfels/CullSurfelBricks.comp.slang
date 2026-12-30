// Level-0 hierarchical Band A surfel brick cull: filters out empty air/interior bricks, bricks beyond 120 m,
// frustum-culled bricks, and bricks occluded behind the current-frame Final Reversed-Z Hi-Z pyramid.
// Compacts surviving bricks and populates indirect dispatch command 0 (1 threadgroup of 64 threads per visible brick).
#include "gpu-surfels/GpuSurfelShared.slang"
#include "visibility-buffer/HiZOcclusionCullCommon.slang"

#ifdef DERIVEAN_DXIL
Sampler2D hiZPyramidTexture : register(t0, space0) : register(s0, space0);
ByteAddressBuffer brickMetadataBuffer : register(t1, space0);
ByteAddressBuffer brickScatterSummaryBuffer : register(t2, space0);
RWStructuredBuffer<uint> visibleBrickIndicesBuffer : register(u0, space1);
RWStructuredBuffer<uint> indirectAndCountersBuffer : register(u1, space1);
ConstantBuffer<GpuSurfelFrameUniforms> frameUniforms : register(b0, space2);
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms : register(b1, space2);
#else
ConstantBuffer<GpuSurfelFrameUniforms> frameUniforms;
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms;
StructuredBuffer<GpuSurfelBrickMetadata> brickMetadataBuffer;
StructuredBuffer<GpuSurfelBrickSummary> brickScatterSummaryBuffer;
RWStructuredBuffer<uint> visibleBrickIndicesBuffer;
RWStructuredBuffer<uint> indirectAndCountersBuffer;
Sampler2D hiZPyramidTexture;
#endif

GpuSurfelBrickMetadata loadBrickMetadata(uint brickIndex) {
#ifdef DERIVEAN_DXIL
    return brickMetadataBuffer.Load<GpuSurfelBrickMetadata>(brickIndex * gpuSurfelBrickMetadataByteStride);
#else
    return brickMetadataBuffer[brickIndex];
#endif
}

GpuSurfelBrickSummary loadBrickSummary(uint slotIndex) {
#ifdef DERIVEAN_DXIL
    return brickScatterSummaryBuffer.Load<GpuSurfelBrickSummary>(slotIndex * gpuSurfelBrickSummaryByteStride);
#else
    return brickScatterSummaryBuffer[slotIndex];
#endif
}

[numthreads(64, 1, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint brickIndex = threadIdentifier.x;
    const uint activeBrickCount = frameUniforms.countsAndHiZMipCount.x;
    if (brickIndex >= activeBrickCount) {
        return;
    }

    const GpuSurfelBrickMetadata metadata = loadBrickMetadata(brickIndex);
    const uint slotIndex = metadata.slotAndRingMetadata.x;
    if (slotIndex >= sparseSdfTotalBrickSlotCapacity) {
        return;
    }
    const GpuSurfelBrickSummary summary = loadBrickSummary(slotIndex);
    if (summary.surfelCountAndElevationBounds.w == 0u || summary.surfelCountAndElevationBounds.x == 0u) {
        return;
    }

    const float brickEdgeMeters = metadata.brickOriginChartAndEdgeMeters.w;
    const float halfEdgeMeters = brickEdgeMeters * 0.5;
    const float minimumElevation = asfloat(summary.surfelCountAndElevationBounds.y);
    const float maximumElevation = asfloat(summary.surfelCountAndElevationBounds.z);
    const float verticalCenterMeters = 0.5 * (minimumElevation + maximumElevation);
    const float verticalHalfExtentMeters = max(0.5 * (maximumElevation - minimumElevation), 0.25) + 0.75;
    const float3 brickCenterChartMeters = float3(
        metadata.brickOriginChartAndEdgeMeters.x + halfEdgeMeters,
        verticalCenterMeters,
        metadata.brickOriginChartAndEdgeMeters.z + halfEdgeMeters);
    const float boundingRadiusMeters =
        sqrt(2.0 * halfEdgeMeters * halfEdgeMeters + verticalHalfExtentMeters * verticalHalfExtentMeters) + 0.75;

    const float maximumSurfelDistanceMeters = frameUniforms.nearFarAndWindParameters.z;
    const float observerDistanceMeters = length(brickCenterChartMeters - frameUniforms.observerChartAndElapsedSeconds.xyz);
    if (observerDistanceMeters - boundingRadiusMeters > maximumSurfelDistanceMeters) {
        return;
    }

    float3 unusedOutwardUnit;
    const float3 centerEyeRelativeMeters = projectPlanetChartPointToEyeRelativeMeters(
        surfaceUniforms, brickCenterChartMeters.xz, brickCenterChartMeters.y, unusedOutwardUnit);
    if (!isBoundingSphereInsideFrustum(frameUniforms.frustumPlanes, centerEyeRelativeMeters, boundingRadiusMeters)) {
        return;
    }

    const uint3 hiZDimensionsAndMipCount = uint3(
        frameUniforms.targetAndHiZDimensions.z, frameUniforms.targetAndHiZDimensions.w,
        frameUniforms.countsAndHiZMipCount.y);
    if (hiZDimensionsAndMipCount.z > 0u &&
        isBoundingSphereOccludedByHiZ(hiZPyramidTexture, frameUniforms.viewProjection,
                                      frameUniforms.hiZViewportOriginAndScaleNormalized, hiZDimensionsAndMipCount,
                                      frameUniforms.nearFarAndWindParameters.x, centerEyeRelativeMeters,
                                      boundingRadiusMeters)) {
        return;
    }

    uint emittedSlot = 0u;
    InterlockedAdd(indirectAndCountersBuffer[0u], 1u, emittedSlot);
    if (emittedSlot < sparseSdfTotalBrickSlotCapacity) {
        visibleBrickIndicesBuffer[emittedSlot] = brickIndex;
    }
}
