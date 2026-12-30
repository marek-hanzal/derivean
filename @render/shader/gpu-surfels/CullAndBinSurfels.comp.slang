// Cohesive per-surfel culling & screen-tile binning kernel (272 lines) dispatched indirectly over visible Band A
// bricks (64 threads/brick): enforces multi-ring partition-of-unity cross-fade, prefix-ordered deterministic distance &
// grazing thinning, wind sway, frustum + current-frame Hi-Z cull, and Path A small vs Path B 16x16 tile binning.
#include "gpu-surfels/GpuSurfelProjection.slang"
#include "sparse-sdf/SparseSdfRaymarchCommon.slang"
#include "visibility-buffer/HiZOcclusionCullCommon.slang"

#ifdef DERIVEAN_DXIL
Sampler2D hiZPyramidTexture : register(t0, space0) : register(s0, space0);
Texture3D<uint> sparseSdfIndirectionClipmap : register(t1, space0);
ByteAddressBuffer visibleBrickIndicesBuffer : register(t2, space0);
ByteAddressBuffer brickMetadataBuffer : register(t3, space0);
ByteAddressBuffer surfelPoolBuffer : register(t4, space0);
RWStructuredBuffer<uint> smallVisibleSurfelIndicesBuffer : register(u0, space1);
RWStructuredBuffer<uint> tileSurfelCountsBuffer : register(u1, space1);
RWStructuredBuffer<uint> tileSurfelListsBuffer : register(u2, space1);
RWStructuredBuffer<uint> indirectAndCountersBuffer : register(u3, space1);
RWStructuredBuffer<uint> nonEmptyTileIndicesBuffer : register(u4, space1);
ConstantBuffer<GpuSurfelFrameUniforms> frameUniforms : register(b0, space2);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b1, space2);
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms : register(b2, space2);
ConstantBuffer<SparseSdfGridUniforms> gridUniforms : register(b3, space2);
#else
ConstantBuffer<GpuSurfelFrameUniforms> frameUniforms;
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms;
ConstantBuffer<SparseSdfGridUniforms> gridUniforms;
StructuredBuffer<uint> visibleBrickIndicesBuffer;
StructuredBuffer<GpuSurfelBrickMetadata> brickMetadataBuffer;
StructuredBuffer<GpuSurfelRecord> surfelPoolBuffer;
RWStructuredBuffer<uint> smallVisibleSurfelIndicesBuffer;
RWStructuredBuffer<uint> tileSurfelCountsBuffer;
RWStructuredBuffer<uint> tileSurfelListsBuffer;
RWStructuredBuffer<uint> indirectAndCountersBuffer;
RWStructuredBuffer<uint> nonEmptyTileIndicesBuffer;
Sampler2D hiZPyramidTexture;
Texture3D<uint> sparseSdfIndirectionClipmap;
#endif

uint loadVisibleBrickIndex(uint visibleIndex) {
#ifdef DERIVEAN_DXIL
    return visibleBrickIndicesBuffer.Load(visibleIndex * 4u);
#else
    return visibleBrickIndicesBuffer[visibleIndex];
#endif
}

GpuSurfelBrickMetadata loadCullBrickMetadata(uint brickIndex) {
#ifdef DERIVEAN_DXIL
    return brickMetadataBuffer.Load<GpuSurfelBrickMetadata>(brickIndex * gpuSurfelBrickMetadataByteStride);
#else
    return brickMetadataBuffer[brickIndex];
#endif
}

GpuSurfelRecord loadCullSurfelRecord(uint surfelPoolIndex) {
#ifdef DERIVEAN_DXIL
    return surfelPoolBuffer.Load<GpuSurfelRecord>(surfelPoolIndex * gpuSurfelRecordByteStride);
#else
    return surfelPoolBuffer[surfelPoolIndex];
#endif
}

float computeRingBoxEdgeMarginMetersOnly(SparseSdfGridUniforms grid, uint ringIndex, float3 chartPointMeters,
                                         out float brickEdgeMetersOut) {
    int3 ringOrigin;
    uint3 ringDimensions;
    fetchSparseSdfRingDescriptor(grid, ringIndex, ringOrigin, ringDimensions, brickEdgeMetersOut);
    const float3 minimumCorner = float3(ringOrigin) * brickEdgeMetersOut;
    const float3 maximumCorner = float3(ringOrigin + int3(ringDimensions)) * brickEdgeMetersOut;
    const float3 distanceToMinimum = chartPointMeters - minimumCorner;
    const float3 distanceToMaximum = maximumCorner - chartPointMeters;
    return min(min(min(distanceToMinimum.x, distanceToMaximum.x), min(distanceToMinimum.y, distanceToMaximum.y)),
               min(distanceToMinimum.z, distanceToMaximum.z));
}

float computeRingBoxEdgeMarginMeters(SparseSdfGridUniforms grid, uint ringIndex, float3 chartPointMeters,
                                     out float brickEdgeMetersOut, out bool residentSlotAvailableOut) {
    const float edgeMarginMeters =
        computeRingBoxEdgeMarginMetersOnly(grid, ringIndex, chartPointMeters, brickEdgeMetersOut);
    residentSlotAvailableOut = false;
    if (edgeMarginMeters > 0.25 * brickEdgeMetersOut) {
        const float inverseEdge = 1.0 / max(brickEdgeMetersOut, 0.25);
        const int3 brickCoordinate = int3(floor(chartPointMeters * inverseEdge));
        const int3 wrapped = wrapSparseSdfIndirectionCoordinatePowerOfTwo(brickCoordinate, ringIndex);
        const int wrappedZ = wrapped.z + int(ringIndex * grid.atlasGridDimensionsAndReserved.w);
        const uint slotValue = sparseSdfIndirectionClipmap.Load(int4(wrapped.x, wrapped.y, wrappedZ, 0));
        residentSlotAvailableOut =
            (slotValue != sparseSdfBrickFallbackCoarserSentinel && slotValue != sparseSdfBrickUnbakedHeightfieldSentinel);
    }
    return edgeMarginMeters;
}

[numthreads(64, 1, 1)]
[shader("compute")]
void computeMain(uint3 groupIdentifier : SV_GroupID, uint3 groupThreadIdentifier : SV_GroupThreadID) {
    const uint visibleBrickIndex = groupIdentifier.x;
    const uint visibleBrickCount = min(indirectAndCountersBuffer[0u], sparseSdfTotalBrickSlotCapacity);
    if (visibleBrickIndex >= visibleBrickCount) {
        return;
    }

    const uint brickIndex = loadVisibleBrickIndex(visibleBrickIndex);
    const GpuSurfelBrickMetadata metadata = loadCullBrickMetadata(brickIndex);
    const uint slotIndex = metadata.slotAndRingMetadata.x;
    const uint surfelPoolIndex = slotIndex * gpuSurfelSlotsPerBrick + groupThreadIdentifier.x;
    const UnpackedGpuSurfel surfel =
        unpackGpuSurfelRecordWithOrigin(loadCullSurfelRecord(surfelPoolIndex), metadata.brickOriginChartAndEdgeMeters);
    if (!surfel.active) {
        return;
    }

    // Smooth distance density fade (full lush density 0..70 m, prefix-ordered thinning across 70..120 m).
    const float maximumDistanceMeters = frameUniforms.nearFarAndWindParameters.z;
    const float observerDistanceMeters =
        length(surfel.chartPositionMeters - frameUniforms.observerChartAndElapsedSeconds.xyz);
    if (observerDistanceMeters > maximumDistanceMeters) {
        return;
    }
    const float distanceDensity =
        1.0 - smoothstep(maximumDistanceMeters * 0.58, maximumDistanceMeters, observerDistanceMeters);

    // Seamless partition-of-unity cross-fade across cascaded Band A rings 0..3 (zero double-thickening or ring seams).
    const uint ringIndex = surfel.ringIndex;
    float ringCoverageWeight = 1.0;
    if (ringIndex + 1u < sparseSdfRingCount) {
        float currentEdgeMeters = 1.0;
        const float currentMargin = computeRingBoxEdgeMarginMetersOnly(
            gridUniforms, ringIndex, surfel.chartPositionMeters, currentEdgeMeters);
        ringCoverageWeight *= smoothstep(0.25 * currentEdgeMeters, 2.25 * currentEdgeMeters, currentMargin);
    }
    if (ringIndex > 0u) {
        float finerEdgeMeters = 1.0;
        bool finerResident = false;
        const float finerMargin = computeRingBoxEdgeMarginMeters(
            gridUniforms, ringIndex - 1u, surfel.chartPositionMeters, finerEdgeMeters, finerResident);
        if (finerResident && finerMargin > 0.25 * finerEdgeMeters) {
            const float finerWeight = smoothstep(0.25 * finerEdgeMeters, 2.25 * finerEdgeMeters, finerMargin);
            ringCoverageWeight *= (1.0 - finerWeight);
        }
    }

    const float effectiveDensity = ringCoverageWeight * distanceDensity;
    if (effectiveDensity <= 1.0e-3) {
        return;
    }

    const float brickEdgeMeters = max(metadata.brickOriginChartAndEdgeMeters.w, 0.25);
    const int3 brickCoordinate = int3(floor(metadata.brickOriginChartAndEdgeMeters.xyz / brickEdgeMeters + 0.5));
    const float prefixRank = computeSurfelStratifiedPrefixRank(surfelPoolIndex, brickCoordinate);
    if (prefixRank >= effectiveDensity) {
        return;
    }

    const float elapsedSeconds = frameUniforms.observerChartAndElapsedSeconds.w;
    const EvaluatedSurfelProjection projection =
        evaluateSurfelScreenProjection(surfel, surfaceUniforms, cameraFrame, elapsedSeconds, true);
    if (!projection.visible) {
        return;
    }
    const float maximumAllowedDiameterPixels = computeMaximumAllowedSurfelDiameterPixels(cameraFrame);
    if (projection.projectedDiameterPixels < 0.35 || projection.projectedDiameterPixels > maximumAllowedDiameterPixels) {
        return;
    }

    // Grazing-angle foreshortening compresses 5-10x more ground area into each 16x16 screen tile; smoothly thin
    // redundant grazing-angle overdraw deterministically via the same stratified prefixRank so tiles never overflow.
    const float3 toCameraUnit = normalize(-projection.centerEyeRelativeMeters);
    const float grazingCosine = abs(dot(projection.normalUnit, toCameraUnit));
    const float grazingDensity = lerp(0.56, 1.0, smoothstep(0.05, 0.42, grazingCosine));
    if (prefixRank >= effectiveDensity * grazingDensity) {
        return;
    }

    const float cullBoundingRadiusMeters = max(
        max(projection.effectiveSemiAxesMeters.x,
            max(projection.effectiveSemiAxesMeters.y, projection.effectiveSemiAxesMeters.z)) * 1.25,
        0.10);
    if (!isBoundingSphereInsideFrustum(frameUniforms.frustumPlanes, projection.centerEyeRelativeMeters,
                                       cullBoundingRadiusMeters)) {
        return;
    }

    const uint3 hiZDimensionsAndMipCount = uint3(
        frameUniforms.targetAndHiZDimensions.z, frameUniforms.targetAndHiZDimensions.w,
        frameUniforms.countsAndHiZMipCount.y);
    if (hiZDimensionsAndMipCount.z > 0u &&
        isBoundingSphereOccludedByHiZ(hiZPyramidTexture, frameUniforms.viewProjection,
                                      frameUniforms.hiZViewportOriginAndScaleNormalized, hiZDimensionsAndMipCount,
                                      frameUniforms.nearFarAndWindParameters.x, projection.centerEyeRelativeMeters,
                                      cullBoundingRadiusMeters)) {
        return;
    }

    const float2 viewportOrigin = float2(frameUniforms.viewportDimensionsAndTileGrid.xy);
    const float2 viewportMaximum = viewportOrigin + float2(frameUniforms.countsAndHiZMipCount.zw);
    const float2 paddedHalfExtentPixels = projection.screenHalfExtentPixels + float2(0.75, 0.75);
    if (projection.screenCenterPixel.x + paddedHalfExtentPixels.x < viewportOrigin.x ||
        projection.screenCenterPixel.y + paddedHalfExtentPixels.y < viewportOrigin.y ||
        projection.screenCenterPixel.x - paddedHalfExtentPixels.x >= viewportMaximum.x ||
        projection.screenCenterPixel.y - paddedHalfExtentPixels.y >= viewportMaximum.y) {
        return;
    }

    const float smallDiameterThresholdPixels = frameUniforms.nearFarAndWindParameters.w;
    const float estimatedPixelArea = 4.0 * projection.screenHalfExtentPixels.x * projection.screenHalfExtentPixels.y;
    if (projection.projectedDiameterPixels <= smallDiameterThresholdPixels ||
        (estimatedPixelArea <= 26.0 && max(projection.screenHalfExtentPixels.x, projection.screenHalfExtentPixels.y) <= 4.25)) {
        uint emittedSlot = 0u;
        InterlockedAdd(indirectAndCountersBuffer[7u], 1u, emittedSlot);
        if (emittedSlot < gpuSurfelMaximumSmallVisibleCount) {
            smallVisibleSurfelIndicesBuffer[emittedSlot] = surfelPoolIndex;
            if ((emittedSlot & 63u) == 0u) {
                uint previousDispatchGroups = 0u;
                InterlockedAdd(indirectAndCountersBuffer[4u], 1u, previousDispatchGroups);
                if (previousDispatchGroups == 0xFFFFFFFFu) {
                    return;
                }
            }
        }
        return;
    }

    // Large foreground surfel (> 4.5 px): bin into tightly-bounded 16x16 screen tiles for zero-contention groupshared raster.
    const uint tileCountX = frameUniforms.viewportDimensionsAndTileGrid.z;
    const uint tileCountY = frameUniforms.viewportDimensionsAndTileGrid.w;
    if (tileCountX == 0u || tileCountY == 0u) {
        return;
    }
    const float2 localCenterPixels = projection.screenCenterPixel - viewportOrigin;
    const float2 clampedMinimumPixels =
        clamp(floor(localCenterPixels - paddedHalfExtentPixels), float2(0.0, 0.0),
              float2(float(frameUniforms.countsAndHiZMipCount.z - 1u),
                     float(frameUniforms.countsAndHiZMipCount.w - 1u)));
    const float2 clampedMaximumPixels =
        clamp(floor(localCenterPixels + paddedHalfExtentPixels), float2(0.0, 0.0),
              float2(float(frameUniforms.countsAndHiZMipCount.z - 1u),
                     float(frameUniforms.countsAndHiZMipCount.w - 1u)));
    const uint minimumTileX = min(uint(clampedMinimumPixels.x) / gpuSurfelTileSizePixels, tileCountX - 1u);
    const uint maximumTileX = min(uint(clampedMaximumPixels.x) / gpuSurfelTileSizePixels, tileCountX - 1u);
    const uint minimumTileY = min(uint(clampedMinimumPixels.y) / gpuSurfelTileSizePixels, tileCountY - 1u);
    const uint maximumTileY = min(uint(clampedMaximumPixels.y) / gpuSurfelTileSizePixels, tileCountY - 1u);

    uint previousLargeCount = 0u;
    InterlockedAdd(indirectAndCountersBuffer[8u], 1u, previousLargeCount);
    if (previousLargeCount == 0xFFFFFFFFu) {
        return;
    }
    [loop]
    for (uint tileY = minimumTileY; tileY <= maximumTileY; ++tileY) {
        [loop]
        for (uint tileX = minimumTileX; tileX <= maximumTileX; ++tileX) {
            const uint tileLinearIndex = tileY * tileCountX + tileX;
            uint tileEntrySlot = 0u;
            InterlockedAdd(tileSurfelCountsBuffer[tileLinearIndex], 1u, tileEntrySlot);
            if (tileEntrySlot == 0u) {
                uint activeTileIndex = 0u;
                InterlockedAdd(indirectAndCountersBuffer[12u], 1u, activeTileIndex);
                nonEmptyTileIndicesBuffer[activeTileIndex] = tileLinearIndex;
            }
            if (tileEntrySlot < gpuSurfelMaximumEntriesPerTile) {
                tileSurfelListsBuffer[tileLinearIndex * gpuSurfelMaximumEntriesPerTile + tileEntrySlot] = surfelPoolIndex;
            } else {
                uint previousOverflowCount = 0u;
                InterlockedAdd(indirectAndCountersBuffer[9u], 1u, previousOverflowCount);
                if (previousOverflowCount == 0xFFFFFFFFu) {
                    return;
                }
            }
        }
    }
}
