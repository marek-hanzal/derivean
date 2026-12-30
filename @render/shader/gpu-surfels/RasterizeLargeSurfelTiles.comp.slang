// Path B: 16x16 screen-tile groupshared compute rasterizer for large foreground surfels (> 4x4 px).
// Loads binned tile surfels into groupshared memory in 64-entry batches, performs analytical ray-ellipsoid intersection
// with screen-AABB rejection and deterministic max(surfelPoolIndex + 1u) tie-breaking, with ZERO global atomics!
#include "gpu-surfels/GpuSurfelProjection.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer tileSurfelCountsBuffer : register(t0, space0);
ByteAddressBuffer tileSurfelListsBuffer : register(t1, space0);
ByteAddressBuffer surfelPoolBuffer : register(t2, space0);
RWStructuredBuffer<uint> visibilityDepthBuffer : register(u0, space1);
RWStructuredBuffer<uint> visibilitySurfelWinnerBuffer : register(u1, space1);
ConstantBuffer<GpuSurfelFrameUniforms> frameUniforms : register(b0, space2);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b1, space2);
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms : register(b2, space2);
#else
ConstantBuffer<GpuSurfelFrameUniforms> frameUniforms;
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms;
StructuredBuffer<uint> tileSurfelCountsBuffer;
StructuredBuffer<uint> tileSurfelListsBuffer;
StructuredBuffer<GpuSurfelRecord> surfelPoolBuffer;
RWStructuredBuffer<uint> visibilityDepthBuffer;
RWStructuredBuffer<uint> visibilitySurfelWinnerBuffer;
#endif

static const uint tileSharedBatchSize = 64u;

struct SharedTileSurfelEntry {
    float4 centerAndWinnerIdentifierBits;
    float4 tangentAndInverseAxisX;
    float4 normalAndInverseAxisY;
    float4 bitangentAndInverseAxisZ;
    float4 screenBoundsPixels;
};

groupshared SharedTileSurfelEntry sharedTileSurfels[tileSharedBatchSize];

uint loadTileSurfelCount(uint tileLinearIndex) {
#ifdef DERIVEAN_DXIL
    return tileSurfelCountsBuffer.Load(tileLinearIndex * 4u);
#else
    return tileSurfelCountsBuffer[tileLinearIndex];
#endif
}

uint loadTileSurfelPoolIndex(uint listEntryIndex) {
#ifdef DERIVEAN_DXIL
    return tileSurfelListsBuffer.Load(listEntryIndex * 4u);
#else
    return tileSurfelListsBuffer[listEntryIndex];
#endif
}

GpuSurfelRecord loadTileSurfelRecord(uint surfelPoolIndex) {
#ifdef DERIVEAN_DXIL
    return surfelPoolBuffer.Load<GpuSurfelRecord>(surfelPoolIndex * gpuSurfelRecordByteStride);
#else
    return surfelPoolBuffer[surfelPoolIndex];
#endif
}

[numthreads(16, 16, 1)]
[shader("compute")]
void computeMain(uint3 groupIdentifier : SV_GroupID, uint3 groupThreadIdentifier : SV_GroupThreadID,
                 uint groupIndex : SV_GroupIndex) {
    const uint tileCountX = frameUniforms.viewportDimensionsAndTileGrid.z;
    const uint tileCountY = frameUniforms.viewportDimensionsAndTileGrid.w;
    if (groupIdentifier.x >= tileCountX || groupIdentifier.y >= tileCountY) {
        return;
    }

    const uint tileLinearIndex = groupIdentifier.y * tileCountX + groupIdentifier.x;
    const uint tileSurfelCount = min(loadTileSurfelCount(tileLinearIndex), gpuSurfelMaximumEntriesPerTile);
    if (tileSurfelCount == 0u) {
        return;
    }

    const uint2 localViewportPixel =
        groupIdentifier.xy * gpuSurfelTileSizePixels + groupThreadIdentifier.xy;
    const uint2 viewportExtent = cameraFrame.viewportExtentAndReserved.xy;
    const uint2 pixelCoordinate = localViewportPixel + cameraFrame.targetAndViewportDimensions.zw;
    const uint targetWidth = cameraFrame.targetAndViewportDimensions.x;
    const uint targetHeight = cameraFrame.targetAndViewportDimensions.y;
    const bool pixelInsideViewport = localViewportPixel.x < viewportExtent.x &&
                                     localViewportPixel.y < viewportExtent.y &&
                                     pixelCoordinate.x < targetWidth && pixelCoordinate.y < targetHeight;

    const float2 pixelCenterCoordinates = float2(pixelCoordinate) + float2(0.5, 0.5);
    const VisibilityPixelRayFrame rayFrame = computeVisibilityPixelRayFrame(pixelCoordinate, cameraFrame);
    const float nearPlaneMeters = max(cameraFrame.viewLookAndNearPlaneMeters.w, 0.05);
    const float farPlaneMeters = max(cameraFrame.viewRightScaledAndFarPlaneMeters.w, 100.0);
    const float elapsedSeconds = frameUniforms.observerChartAndElapsedSeconds.w;

    const uint pixelLinearIndex = pixelInsideViewport ? (pixelCoordinate.y * targetWidth + pixelCoordinate.x) : 0u;
    uint bestDepthBits = pixelInsideViewport ? visibilityDepthBuffer[pixelLinearIndex] : 0u;
    uint bestWinnerIdentifier = pixelInsideViewport ? visibilitySurfelWinnerBuffer[pixelLinearIndex] : 0u;
    bool winnerUpdated = false;

    const uint tileListBaseOffset = tileLinearIndex * gpuSurfelMaximumEntriesPerTile;
    [loop]
    for (uint batchStart = 0u; batchStart < tileSurfelCount; batchStart += tileSharedBatchSize) {
        const uint batchCount = min(tileSharedBatchSize, tileSurfelCount - batchStart);
        if (groupIndex < batchCount) {
            const uint surfelPoolIndex = loadTileSurfelPoolIndex(tileListBaseOffset + batchStart + groupIndex);
            const UnpackedGpuSurfel surfel = unpackGpuSurfelRecord(loadTileSurfelRecord(surfelPoolIndex));
            const EvaluatedSurfelProjection projection =
                evaluateSurfelScreenProjection(surfel, surfaceUniforms, cameraFrame, elapsedSeconds, false);
            SharedTileSurfelEntry entry;
            if (projection.visible) {
                const float3 inverseAxes =
                    1.0 / max(projection.effectiveSemiAxesMeters, float3(1.0e-4, 1.0e-4, 1.0e-4));
                const float2 paddedHalfExtent = projection.screenHalfExtentPixels + float2(1.0, 1.0);
                entry.centerAndWinnerIdentifierBits =
                    float4(projection.centerEyeRelativeMeters, asfloat(surfelPoolIndex + 1u));
                entry.tangentAndInverseAxisX = float4(projection.tangentUnit, inverseAxes.x);
                entry.normalAndInverseAxisY = float4(projection.normalUnit, inverseAxes.y);
                entry.bitangentAndInverseAxisZ = float4(projection.bitangentUnit, inverseAxes.z);
                entry.screenBoundsPixels = float4(
                    projection.screenCenterPixel.x - paddedHalfExtent.x, projection.screenCenterPixel.y - paddedHalfExtent.y,
                    projection.screenCenterPixel.x + paddedHalfExtent.x, projection.screenCenterPixel.y + paddedHalfExtent.y);
            } else {
                entry.centerAndWinnerIdentifierBits = float4(0.0, 0.0, 0.0, asfloat(0u));
                entry.tangentAndInverseAxisX = float4(1.0, 0.0, 0.0, 1.0);
                entry.normalAndInverseAxisY = float4(0.0, 1.0, 0.0, 1.0);
                entry.bitangentAndInverseAxisZ = float4(0.0, 0.0, 1.0, 1.0);
                entry.screenBoundsPixels = float4(1.0e9, 1.0e9, -1.0e9, -1.0e9);
            }
            sharedTileSurfels[groupIndex] = entry;
        }
        GroupMemoryBarrierWithGroupSync();

        if (pixelInsideViewport) {
            [loop]
            for (uint entryIndex = 0u; entryIndex < batchCount; ++entryIndex) {
                const SharedTileSurfelEntry entry = sharedTileSurfels[entryIndex];
                if (pixelCenterCoordinates.x < entry.screenBoundsPixels.x ||
                    pixelCenterCoordinates.x > entry.screenBoundsPixels.z ||
                    pixelCenterCoordinates.y < entry.screenBoundsPixels.y ||
                    pixelCenterCoordinates.y > entry.screenBoundsPixels.w) {
                    continue;
                }
                const uint candidateWinnerIdentifier = asuint(entry.centerAndWinnerIdentifierBits.w);
                if (candidateWinnerIdentifier == 0u) {
                    continue;
                }
                float hitLinearDepthMeters = 0.0;
                float3 unusedLocalHitUnit;
                const float3 inverseSemiAxesPerMeter = float3(
                    entry.tangentAndInverseAxisX.w, entry.normalAndInverseAxisY.w, entry.bitangentAndInverseAxisZ.w);
                if (!intersectOrientedSurfelEllipsoid(entry.centerAndWinnerIdentifierBits.xyz,
                                                      entry.tangentAndInverseAxisX.xyz, entry.normalAndInverseAxisY.xyz,
                                                      entry.bitangentAndInverseAxisZ.xyz, inverseSemiAxesPerMeter,
                                                      rayFrame.centerRay, nearPlaneMeters, hitLinearDepthMeters,
                                                      unusedLocalHitUnit)) {
                    continue;
                }
                const float deviceDepth =
                    convertLinearViewDepthToReversedZ(hitLinearDepthMeters, nearPlaneMeters, farPlaneMeters);
                if (deviceDepth <= 0.0 || deviceDepth >= 1.0) {
                    continue;
                }
                const uint candidateDepthBits = asuint(deviceDepth);
                if (candidateDepthBits > bestDepthBits ||
                    (candidateDepthBits == bestDepthBits && candidateWinnerIdentifier > bestWinnerIdentifier)) {
                    bestDepthBits = candidateDepthBits;
                    bestWinnerIdentifier = candidateWinnerIdentifier;
                    winnerUpdated = true;
                }
            }
        }
        GroupMemoryBarrierWithGroupSync();
    }

    if (pixelInsideViewport && winnerUpdated) {
        visibilityDepthBuffer[pixelLinearIndex] = bestDepthBits;
        visibilitySurfelWinnerBuffer[pixelLinearIndex] = bestWinnerIdentifier;
    }
}
