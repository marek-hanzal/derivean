// Shared Nanite-style 64-bit Visibility Buffer software rasterizer packing, portable atomic-max helper, and
// two-queue screen-space micro-meshlet classifier (Karis, Stubbe & Wihlidal, SIGGRAPH 2021; docs/credits.md).
// Shared across AdaptiveTerrainRenderer and GpuTerrainMeshletRenderer with zero duplicated shader logic.
#pragma once

#include "gpu-meshlets/GpuTerrainMeshletShared.slang"

static const uint softwareVisibilityTriangleBitCount = 8u;
static const uint softwareVisibilityTriangleMask = 0xFFu;
static const uint softwareVisibilityMeshletMask = 0x00FFFFFFu;

static const float softwareRasterDefaultMaximumTriangleSpanPixels = 2.5;
static const float softwareRasterDefaultMaximumMeshletExtentPixels = 96.0;
static const float softwareRasterDefaultSmallMeshletExtentPixels = 32.0;
static const float softwareRasterMaximumSafeFixedPointExtentPixels = 112.0;
static const float softwareRasterSubpixelScale = 256.0;
static const float softwareRasterInverseSubpixelScale = 1.0 / 256.0;

// Matches C++ GpuMeshletSoftwareRasterUniforms (32 bytes, 2 x uint4 std140).
struct GpuMeshletSoftwareRasterUniforms {
    // x = softwareListBaseOffset, y = softwareCountWordOffset, z = maximumMeshletCount, w = rasterPassPhase (0 or 1).
    uint4 dispatchAndPassOptions;
    // x = clearRowGroupCountX, y = clearViewportHeightPixels, z = reserved0, w = reserved1.
    uint4 clearGridAndReserved;
};

static const uint softwareRasterBoundsMinimumXWordOffset = 16u;
static const uint softwareRasterBoundsMinimumYWordOffset = 17u;
static const uint softwareRasterBoundsMaximumXWordOffset = 18u;
static const uint softwareRasterBoundsMaximumYWordOffset = 19u;

struct MeshletScreenSpaceClassification {
    bool outsideFrustum;
    bool routeToSoftwareRasterizer;
    float screenExtentPixelsX;
    float screenExtentPixelsY;
    float averageTriangleSpanPixels;
    float2 minimumScreenPixels;
    float2 maximumScreenPixels;
};

uint packSoftwareVisibilityPayload(uint meshletIndex, uint triangleIndex) {
    return ((meshletIndex & softwareVisibilityMeshletMask) << softwareVisibilityTriangleBitCount) |
           (triangleIndex & softwareVisibilityTriangleMask);
}

void unpackSoftwareVisibilityPayload(uint packedPayload, out uint meshletIndexOut, out uint triangleIndexOut) {
    meshletIndexOut = packedPayload >> softwareVisibilityTriangleBitCount;
    triangleIndexOut = packedPayload & softwareVisibilityTriangleMask;
}

uint64_t packSoftwareVisibilityEntry64(uint depthBits, uint meshletIndex, uint triangleIndex) {
    return (uint64_t(depthBits) << 32u) | uint64_t(packSoftwareVisibilityPayload(meshletIndex, triangleIndex));
}

void unpackSoftwareVisibilityEntry64(uint64_t packedEntry, out uint depthBitsOut, out uint meshletIndexOut,
                                     out uint triangleIndexOut) {
    depthBitsOut = uint(packedEntry >> 32u);
    unpackSoftwareVisibilityPayload(uint(packedEntry & 0xFFFFFFFFu), meshletIndexOut, triangleIndexOut);
}

// Evaluates exact clip-volume frustum outcodes and screen-space bounding extent over an 8-corner eye-relative box
// to split surviving meshlets into the Software Rasterizer queue (micro-triangles) vs Hardware Rasterizer queue.
MeshletScreenSpaceClassification classifyMeshletBoundingBoxForSoftwareRasterizer(
    float3 cornerPositionsEyeRelative[8], float4x4 viewProjectionMatrix, float viewportOriginX, float viewportOriginY,
    float viewportWidthPixels, float viewportHeightPixels, float nearPlaneMeters, float maximumTriangleSpanPixels,
    float maximumMeshletExtentPixels, bool allowSoftwareRasterizer
) {
    MeshletScreenSpaceClassification result;
    result.outsideFrustum = false;
    result.routeToSoftwareRasterizer = false;
    result.screenExtentPixelsX = 0.0;
    result.screenExtentPixelsY = 0.0;
    result.averageTriangleSpanPixels = 0.0;
    result.minimumScreenPixels = float2(0.0, 0.0);
    result.maximumScreenPixels = float2(0.0, 0.0);

    // Bitmask of clip planes violated by EVERY corner: 1=left, 2=right, 4=bottom, 8=top, 16=near (z > w), 32=far (z < 0).
    uint commonOutsideMask = 0x3Fu;
    float minimumClipW = 1.0e30;
    float2 minimumScreenPixels = float2(1.0e30, 1.0e30);
    float2 maximumScreenPixels = float2(-1.0e30, -1.0e30);
    const float nearSafetyThresholdW = max(nearPlaneMeters * 4.0, 0.5);

    [unroll]
    for (uint cornerIndex = 0u; cornerIndex < 8u; ++cornerIndex) {
        const float4 clipPosition = mul(viewProjectionMatrix, float4(cornerPositionsEyeRelative[cornerIndex], 1.0));
        uint cornerOutsideMask = 0u;
        if (clipPosition.x < -clipPosition.w) {
            cornerOutsideMask |= 1u;
        }
        if (clipPosition.x > clipPosition.w) {
            cornerOutsideMask |= 2u;
        }
        if (clipPosition.y < -clipPosition.w) {
            cornerOutsideMask |= 4u;
        }
        if (clipPosition.y > clipPosition.w) {
            cornerOutsideMask |= 8u;
        }
        if (clipPosition.z > clipPosition.w) {
            cornerOutsideMask |= 16u;
        }
        if (clipPosition.z < 0.0) {
            cornerOutsideMask |= 32u;
        }
        commonOutsideMask &= cornerOutsideMask;
        minimumClipW = min(minimumClipW, clipPosition.w);
        if (clipPosition.w > 1.0e-4) {
            const float inverseClipW = 1.0 / clipPosition.w;
            const float normalizedDeviceX = clipPosition.x * inverseClipW;
            const float normalizedDeviceY = clipPosition.y * inverseClipW;
            const float2 screenPixels = float2(
                viewportOriginX + (normalizedDeviceX * 0.5 + 0.5) * viewportWidthPixels,
                viewportOriginY + (0.5 - normalizedDeviceY * 0.5) * viewportHeightPixels);
            minimumScreenPixels = min(minimumScreenPixels, screenPixels);
            maximumScreenPixels = max(maximumScreenPixels, screenPixels);
        }
    }

    if (commonOutsideMask != 0u) {
        result.outsideFrustum = true;
        return result;
    }
    if (!allowSoftwareRasterizer || minimumClipW <= nearSafetyThresholdW || maximumTriangleSpanPixels <= 0.0) {
        return result;
    }

    const float extentX = max(maximumScreenPixels.x - minimumScreenPixels.x, 0.0);
    const float extentY = max(maximumScreenPixels.y - minimumScreenPixels.y, 0.0);
    const float maximumExtentPixels = max(extentX, extentY);
    const float projectedAreaPixels = extentX * extentY;
    const float averageTriangleSpanPixels =
        sqrt(projectedAreaPixels / float(gpuTerrainMeshletQuadsPerSide * gpuTerrainMeshletQuadsPerSide * 2u));

    result.screenExtentPixelsX = extentX;
    result.screenExtentPixelsY = extentY;
    result.averageTriangleSpanPixels = averageTriangleSpanPixels;
    result.minimumScreenPixels = minimumScreenPixels;
    result.maximumScreenPixels = maximumScreenPixels;

    const float effectiveMaximumExtentPixels =
        clamp(maximumMeshletExtentPixels > 0.0 ? maximumMeshletExtentPixels : softwareRasterDefaultMaximumMeshletExtentPixels,
              4.0, softwareRasterMaximumSafeFixedPointExtentPixels);
    const bool smallEnoughForSoftware =
        (maximumExtentPixels <= effectiveMaximumExtentPixels) &&
        (averageTriangleSpanPixels <= maximumTriangleSpanPixels);
    result.routeToSoftwareRasterizer = smallEnoughForSoftware;
    return result;
}

void expandSoftwareRasterScreenBounds(RWStructuredBuffer<uint> indirectBuffer,
                                      MeshletScreenSpaceClassification classification, int viewportMinimumX,
                                      int viewportMinimumY, int viewportMaximumX, int viewportMaximumY) {
    const uint clampedMinimumX = uint(clamp(int(floor(classification.minimumScreenPixels.x)) - 1, viewportMinimumX,
                                            viewportMaximumX));
    const uint clampedMinimumY = uint(clamp(int(floor(classification.minimumScreenPixels.y)) - 1, viewportMinimumY,
                                            viewportMaximumY));
    const uint clampedMaximumX = uint(clamp(int(ceil(classification.maximumScreenPixels.x)) + 1, viewportMinimumX,
                                            viewportMaximumX));
    const uint clampedMaximumY = uint(clamp(int(ceil(classification.maximumScreenPixels.y)) + 1, viewportMinimumY,
                                            viewportMaximumY));
    uint previousMinimumX = 0u;
    uint previousMinimumY = 0u;
    uint previousMaximumX = 0u;
    uint previousMaximumY = 0u;
    InterlockedMin(indirectBuffer[softwareRasterBoundsMinimumXWordOffset], clampedMinimumX, previousMinimumX);
    InterlockedMin(indirectBuffer[softwareRasterBoundsMinimumYWordOffset], clampedMinimumY, previousMinimumY);
    InterlockedMax(indirectBuffer[softwareRasterBoundsMaximumXWordOffset], clampedMaximumX, previousMaximumX);
    InterlockedMax(indirectBuffer[softwareRasterBoundsMaximumYWordOffset], clampedMaximumY, previousMaximumY);
    if ((previousMinimumX & previousMinimumY & previousMaximumX & previousMaximumY) == 0xFFFFFFFFu) {
        return;
    }
}
