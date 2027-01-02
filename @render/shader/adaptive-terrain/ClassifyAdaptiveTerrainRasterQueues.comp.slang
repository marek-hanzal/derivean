// Two-queue screen-space classifier for Adaptive GPU Terrain leaves (Karis, Stubbe & Wihlidal, SIGGRAPH 2021;
// docs/credits.md): routes non-near-clipped micro-triangle leaves to the Software Rasterizer indirect compute queue
// and large / near-clipped leaves to the Hardware Rasterizer indirect draw queue using the exact jittered camera.
#include "adaptive-terrain/AdaptiveTerrainShared.slang"
#include "gpu-meshlets/GpuMeshletSoftwareRasterCommon.slang"
#include "planet-surface/PlanetChartProjectionCommon.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"

// Matches C++ AdaptiveTerrainRasterClassifyUniforms (32 bytes, 2 x 16B std140).
struct AdaptiveTerrainRasterClassifyUniforms {
    // x = passMode (0 = reset indirect queues, 1 = classify leaves), y = enableSoftwareRasterizer (0 or 1),
    // z = clearSoftwareVisibilityRowGroupsX, w = clearSoftwareVisibilityViewportHeightPixels.
    uint4 modeAndClearGrid;
    // x = maximumTriangleSpanPixels, y = maximumMeshletExtentPixels, z = nearPlaneMeters, w = reserved.
    float4 thresholdsAndNearPlane;
};

#ifdef DERIVEAN_DXIL
ByteAddressBuffer quadtreeCounters : register(t0, space0);
ByteAddressBuffer patchQuantizationBounds : register(t1, space0);
RWStructuredBuffer<uint> hardwareVisibleLeafIndices : register(u0, space1);
RWStructuredBuffer<uint> softwareVisibleLeafIndices : register(u1, space1);
RWStructuredBuffer<uint> rasterQueueIndirectCommands : register(u2, space1);
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms : register(b0, space2);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b1, space2);
ConstantBuffer<AdaptiveTerrainRasterClassifyUniforms> classifyUniforms : register(b2, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms;
[[vk::binding(1, 2)]] ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
[[vk::binding(2, 2)]] ConstantBuffer<AdaptiveTerrainRasterClassifyUniforms> classifyUniforms;
[[vk::binding(0, 0)]] StructuredBuffer<uint> quadtreeCounters;
[[vk::binding(1, 0)]] StructuredBuffer<GpuTerrainMeshletQuantizationBounds> patchQuantizationBounds;
[[vk::binding(0, 1)]] RWStructuredBuffer<uint> hardwareVisibleLeafIndices;
[[vk::binding(1, 1)]] RWStructuredBuffer<uint> softwareVisibleLeafIndices;
[[vk::binding(2, 1)]] RWStructuredBuffer<uint> rasterQueueIndirectCommands;
#endif

uint loadAdaptiveQuadtreeCounterWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return quadtreeCounters.Load(wordIndex * 4u);
#else
    return quadtreeCounters[wordIndex];
#endif
}

GpuTerrainMeshletQuantizationBounds loadAdaptivePatchBounds(uint leafIndex) {
#ifdef DERIVEAN_DXIL
    return patchQuantizationBounds.Load<GpuTerrainMeshletQuantizationBounds>(
        leafIndex * gpuTerrainMeshletQuantizationBoundsByteStride);
#else
    return patchQuantizationBounds[leafIndex];
#endif
}

[numthreads(64, 1, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint passMode = classifyUniforms.modeAndClearGrid.x;
    if (passMode == 0u) {
        if (threadIdentifier.x == 0u) {
            // [0..4]: SDL_GPUIndexedIndirectDrawCommand {576, hwLeafCount, 0, 0, 0}.
            rasterQueueIndirectCommands[0u] = gpuTerrainMeshletTotalIndexCount;
            rasterQueueIndirectCommands[1u] = 0u;
            rasterQueueIndirectCommands[2u] = 0u;
            rasterQueueIndirectCommands[3u] = 0u;
            rasterQueueIndirectCommands[4u] = 0u;
            // [5]: total camera-visible leaves, [6]: frustum-skipped shadow-only leaves, [7]: activeLeafCount snapshot.
            rasterQueueIndirectCommands[5u] = 0u;
            rasterQueueIndirectCommands[6u] = 0u;
            rasterQueueIndirectCommands[7u] =
                min(loadAdaptiveQuadtreeCounterWord(1u), adaptiveTerrainMaximumLeafPatches);
            // [8..10]: SDL_GPUIndirectDispatchCommand {swLeafCount, 1, 1} for SoftwareRasterizeGpuMeshlets.
            rasterQueueIndirectCommands[8u] = 0u;
            rasterQueueIndirectCommands[9u] = 1u;
            rasterQueueIndirectCommands[10u] = 1u;
            rasterQueueIndirectCommands[11u] = 0u;
            // [12..14]: SDL_GPUIndirectDispatchCommand {clearGroupsX, 1, 1} for ClearSoftwareVisibilityBuffer.
            rasterQueueIndirectCommands[12u] = 0u;
            rasterQueueIndirectCommands[13u] = 1u;
            rasterQueueIndirectCommands[14u] = 1u;
            rasterQueueIndirectCommands[15u] = 0u;
            // [16..19]: Screen-space bounding rect of SW-routed meshlets [minX, minY, maxX, maxY] for tight clear/sync.
            rasterQueueIndirectCommands[softwareRasterBoundsMinimumXWordOffset] = 0x7FFFFFFFu;
            rasterQueueIndirectCommands[softwareRasterBoundsMinimumYWordOffset] = 0x7FFFFFFFu;
            rasterQueueIndirectCommands[softwareRasterBoundsMaximumXWordOffset] = 0u;
            rasterQueueIndirectCommands[softwareRasterBoundsMaximumYWordOffset] = 0u;
        }
        return;
    }

    const uint activeLeafCount = min(loadAdaptiveQuadtreeCounterWord(1u), adaptiveTerrainMaximumLeafPatches);
    const uint leafIndex = threadIdentifier.x;
    if (leafIndex >= activeLeafCount) {
        return;
    }

    const GpuTerrainMeshletQuantizationBounds bounds = loadAdaptivePatchBounds(leafIndex);
    const float originWestMeters = bounds.originAndHorizontalEdgeMeters.x;
    const float minimumElevationMeters = bounds.originAndHorizontalEdgeMeters.y;
    const float originNorthMeters = bounds.originAndHorizontalEdgeMeters.z;
    const float edgeMeters = bounds.originAndHorizontalEdgeMeters.w;
    const float elevationSpanMeters = bounds.elevationSpanSkirtAndMetadata.x;
    const float skirtDropMeters = bounds.elevationSpanSkirtAndMetadata.y;
    const float planetRadiusMeters = max(surfaceUniforms.eyeMetersAndRadius.w, 1.0);
    const float curvatureSagittaMeters = (edgeMeters * edgeMeters) / max(4.0 * planetRadiusMeters, 1.0);
    const float lowerElevationMeters = minimumElevationMeters - skirtDropMeters - curvatureSagittaMeters;
    const float upperElevationMeters = minimumElevationMeters + elevationSpanMeters + curvatureSagittaMeters;

    float3 cornersEyeRelative[8];
    [unroll]
    for (uint cornerIndex = 0u; cornerIndex < 8u; ++cornerIndex) {
        const float eastMeters = originWestMeters + ((cornerIndex & 1u) != 0u ? edgeMeters : 0.0);
        const float southMeters = originNorthMeters + ((cornerIndex & 2u) != 0u ? edgeMeters : 0.0);
        const float elevationMeters = (cornerIndex & 4u) != 0u ? upperElevationMeters : lowerElevationMeters;
        float3 unusedOutwardUnit;
        cornersEyeRelative[cornerIndex] = projectPlanetChartPointToEyeRelativeMeters(
            surfaceUniforms, float2(eastMeters, southMeters), elevationMeters, unusedOutwardUnit);
    }

    const bool allowSoftwareRasterizer = classifyUniforms.modeAndClearGrid.y != 0u;
    const MeshletScreenSpaceClassification classification = classifyMeshletBoundingBoxForSoftwareRasterizer(
        cornersEyeRelative, surfaceUniforms.viewProjection, float(cameraFrame.targetAndViewportDimensions.z),
        float(cameraFrame.targetAndViewportDimensions.w), float(cameraFrame.viewportExtentAndReserved.x),
        float(cameraFrame.viewportExtentAndReserved.y), classifyUniforms.thresholdsAndNearPlane.z,
        classifyUniforms.thresholdsAndNearPlane.x, classifyUniforms.thresholdsAndNearPlane.y, allowSoftwareRasterizer);

    if (classification.outsideFrustum) {
        uint skippedSlot = 0u;
        InterlockedAdd(rasterQueueIndirectCommands[6u], 1u, skippedSlot);
        if (skippedSlot == 0xFFFFFFFFu) {
            return;
        }
        return;
    }

    if (classification.routeToSoftwareRasterizer) {
        uint softwareSlot = 0u;
        InterlockedAdd(rasterQueueIndirectCommands[8u], 1u, softwareSlot);
        if (softwareSlot < adaptiveTerrainMaximumLeafPatches) {
            softwareVisibleLeafIndices[softwareSlot] = leafIndex;
        }
        if (softwareSlot == 0u) {
            rasterQueueIndirectCommands[12u] = classifyUniforms.modeAndClearGrid.z;
            rasterQueueIndirectCommands[13u] = classifyUniforms.modeAndClearGrid.w;
        }
        const int viewportMinimumX = int(cameraFrame.targetAndViewportDimensions.z);
        const int viewportMinimumY = int(cameraFrame.targetAndViewportDimensions.w);
        const int viewportMaximumX =
            max(viewportMinimumX + int(cameraFrame.viewportExtentAndReserved.x) - 1, viewportMinimumX);
        const int viewportMaximumY =
            max(viewportMinimumY + int(cameraFrame.viewportExtentAndReserved.y) - 1, viewportMinimumY);
        expandSoftwareRasterScreenBounds(rasterQueueIndirectCommands, classification, viewportMinimumX,
                                         viewportMinimumY, viewportMaximumX, viewportMaximumY);
    } else {
        uint hardwareSlot = 0u;
        InterlockedAdd(rasterQueueIndirectCommands[1u], 1u, hardwareSlot);
        if (hardwareSlot < adaptiveTerrainMaximumLeafPatches) {
            hardwareVisibleLeafIndices[hardwareSlot] = leafIndex;
        }
    }
}
