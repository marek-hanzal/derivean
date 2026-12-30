// Path B: Indirect-dispatched 16x16 screen-tile groupshared compute rasterizer for non-empty large-surfel tiles.
// Precomputes ellipsoid localOriginScaled, quadraticC, scaled orthonormal axes, and upper-bound reversed-Z depth ONCE
// cooperatively per surfel in groupshared memory, then evaluates exact ray-ellipsoid hits with ZERO global atomics!
#include "gpu-surfels/GpuSurfelProjection.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer tileSurfelCountsBuffer : register(t0, space0);
ByteAddressBuffer tileSurfelListsBuffer : register(t1, space0);
ByteAddressBuffer surfelPoolBuffer : register(t2, space0);
ByteAddressBuffer brickSlotOriginBuffer : register(t3, space0);
ByteAddressBuffer nonEmptyTileIndicesBuffer : register(t4, space0);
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
StructuredBuffer<float4> brickSlotOriginBuffer;
StructuredBuffer<uint> nonEmptyTileIndicesBuffer;
RWStructuredBuffer<uint> visibilityDepthBuffer;
RWStructuredBuffer<uint> visibilitySurfelWinnerBuffer;
#endif

static const uint tileSharedBatchSize = 64u;

struct SharedTileSurfelEntry {
    // xyz = localOriginScaled, w = quadraticC = dot(localOriginScaled, localOriginScaled) - 1.0.
    float4 localOriginScaledAndQuadraticC;
    // xyz = tangentUnit * inverseAxes.x, w = asfloat(surfelPoolIndex + 1u).
    float4 tangentScaledAndWinnerBits;
    // xyz = normalUnit * inverseAxes.y, w = asfloat(maximumPossibleDeviceDepthBits).
    float4 normalScaledAndMaximumDepthBits;
    // xyz = bitangentUnit * inverseAxes.z, w = reserved.
    float4 bitangentScaledAndReserved;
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

float4 loadTileSurfelBrickOrigin(uint slotIndex) {
#ifdef DERIVEAN_DXIL
    return brickSlotOriginBuffer.Load<float4>(slotIndex * gpuSurfelBrickSlotOriginByteStride);
#else
    return brickSlotOriginBuffer[slotIndex];
#endif
}

uint loadNonEmptyTileLinearIndex(uint activeTileIndex) {
#ifdef DERIVEAN_DXIL
    return nonEmptyTileIndicesBuffer.Load(activeTileIndex * 4u);
#else
    return nonEmptyTileIndicesBuffer[activeTileIndex];
#endif
}

[numthreads(16, 16, 1)]
[shader("compute")]
void computeMain(uint3 groupIdentifier : SV_GroupID, uint3 groupThreadIdentifier : SV_GroupThreadID,
                 uint groupIndex : SV_GroupIndex) {
    const uint tileCountX = frameUniforms.viewportDimensionsAndTileGrid.z;
    const uint tileCountY = frameUniforms.viewportDimensionsAndTileGrid.w;
    if (tileCountX == 0u || tileCountY == 0u) {
        return;
    }

    const uint tileLinearIndex = loadNonEmptyTileLinearIndex(groupIdentifier.x);
    const uint tileX = tileLinearIndex % tileCountX;
    const uint tileY = tileLinearIndex / tileCountX;
    if (tileY >= tileCountY) {
        return;
    }
    const uint tileSurfelCount = min(loadTileSurfelCount(tileLinearIndex), gpuSurfelMaximumEntriesPerTile);
    if (tileSurfelCount == 0u) {
        return;
    }

    const uint2 localViewportPixel =
        uint2(tileX, tileY) * gpuSurfelTileSizePixels + groupThreadIdentifier.xy;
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
            const UnpackedGpuSurfel surfel = unpackGpuSurfelRecordWithOrigin(
                loadTileSurfelRecord(surfelPoolIndex), loadTileSurfelBrickOrigin(surfelPoolIndex >> 6u));
            const EvaluatedSurfelProjection projection =
                evaluateSurfelScreenProjection(surfel, surfaceUniforms, cameraFrame, elapsedSeconds, false);
            SharedTileSurfelEntry entry;
            if (projection.visible) {
                const float3 inverseAxes =
                    1.0 / max(projection.effectiveSemiAxesMeters, float3(1.0e-4, 1.0e-4, 1.0e-4));
                const float3 tangentScaled = projection.tangentUnit * inverseAxes.x;
                const float3 normalScaled = projection.normalUnit * inverseAxes.y;
                const float3 bitangentScaled = projection.bitangentUnit * inverseAxes.z;
                const float3 localOriginScaled = float3(
                    dot(-projection.centerEyeRelativeMeters, tangentScaled),
                    dot(-projection.centerEyeRelativeMeters, normalScaled),
                    dot(-projection.centerEyeRelativeMeters, bitangentScaled));
                const float quadraticC = dot(localOriginScaled, localOriginScaled) - 1.0;
                const float maximumAxisMeters = max(
                    projection.effectiveSemiAxesMeters.x,
                    max(projection.effectiveSemiAxesMeters.y, projection.effectiveSemiAxesMeters.z));
                const float closestLinearDepthMeters =
                    max(projection.linearCenterDepthMeters - maximumAxisMeters * 1.05, nearPlaneMeters);
                const float maximumPossibleDepth =
                    convertLinearViewDepthToReversedZ(closestLinearDepthMeters, nearPlaneMeters, farPlaneMeters);
                const uint maximumPossibleDepthBits = asuint(clamp(maximumPossibleDepth, 0.0, 1.0));
                const float2 paddedHalfExtent = projection.screenHalfExtentPixels + float2(1.0, 1.0);

                entry.localOriginScaledAndQuadraticC = float4(localOriginScaled, quadraticC);
                entry.tangentScaledAndWinnerBits = float4(tangentScaled, asfloat(surfelPoolIndex + 1u));
                entry.normalScaledAndMaximumDepthBits = float4(normalScaled, asfloat(maximumPossibleDepthBits));
                entry.bitangentScaledAndReserved = float4(bitangentScaled, 0.0);
                entry.screenBoundsPixels = float4(
                    projection.screenCenterPixel.x - paddedHalfExtent.x, projection.screenCenterPixel.y - paddedHalfExtent.y,
                    projection.screenCenterPixel.x + paddedHalfExtent.x, projection.screenCenterPixel.y + paddedHalfExtent.y);
            } else {
                entry.localOriginScaledAndQuadraticC = float4(0.0, 0.0, 0.0, 1.0);
                entry.tangentScaledAndWinnerBits = float4(1.0, 0.0, 0.0, asfloat(0u));
                entry.normalScaledAndMaximumDepthBits = float4(0.0, 1.0, 0.0, asfloat(0u));
                entry.bitangentScaledAndReserved = float4(0.0, 0.0, 1.0, 0.0);
                entry.screenBoundsPixels = float4(1.0e9, 1.0e9, -1.0e9, -1.0e9);
            }
            sharedTileSurfels[groupIndex] = entry;
        }
        GroupMemoryBarrierWithGroupSync();

        if (pixelInsideViewport) {
            [loop]
            for (uint entryIndex = 0u; entryIndex < batchCount; ++entryIndex) {
                const float4 screenBounds = sharedTileSurfels[entryIndex].screenBoundsPixels;
                if (pixelCenterCoordinates.x < screenBounds.x || pixelCenterCoordinates.x > screenBounds.z ||
                    pixelCenterCoordinates.y < screenBounds.y || pixelCenterCoordinates.y > screenBounds.w) {
                    continue;
                }
                const float4 normalScaledAndMaxDepth = sharedTileSurfels[entryIndex].normalScaledAndMaximumDepthBits;
                if (asuint(normalScaledAndMaxDepth.w) < bestDepthBits) {
                    continue;
                }
                const float4 tangentScaledAndWinner = sharedTileSurfels[entryIndex].tangentScaledAndWinnerBits;
                const uint candidateWinnerIdentifier = asuint(tangentScaledAndWinner.w);
                if (candidateWinnerIdentifier == 0u) {
                    continue;
                }
                const float4 localOriginAndC = sharedTileSurfels[entryIndex].localOriginScaledAndQuadraticC;
                const float3 bitangentScaled = sharedTileSurfels[entryIndex].bitangentScaledAndReserved.xyz;
                const float3 localDirectionScaled = float3(
                    dot(rayFrame.centerRay, tangentScaledAndWinner.xyz),
                    dot(rayFrame.centerRay, normalScaledAndMaxDepth.xyz),
                    dot(rayFrame.centerRay, bitangentScaled));
                const float quadraticA = dot(localDirectionScaled, localDirectionScaled);
                const float quadraticB = dot(localOriginAndC.xyz, localDirectionScaled);
                const float discriminant = quadraticB * quadraticB - quadraticA * localOriginAndC.w;
                if (discriminant < 0.0 || quadraticA <= 1.0e-8) {
                    continue;
                }
                const float hitLinearDepthMeters = (-quadraticB - sqrt(discriminant)) / quadraticA;
                if (hitLinearDepthMeters <= nearPlaneMeters) {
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
