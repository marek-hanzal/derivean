// GPU-Driven Band B/C Meshlet Culling (Frustum + Backface Normal Cone + Band A Inner Cutout + 2-Pass Reversed-Z Hi-Z
// Occlusion Culling) with Nanite-style Two-Queue Screen-Space Classification routing non-near-clipped micro-triangle
// meshlets to the Software Rasterizer compute dispatch queue and large/near-clipped/cutout meshlets to Hardware Raster.
// References: Greene, Kass & Miller (1993); Haar & Aaltonen (2015); Karis, Stubbe & Wihlidal (2021) (docs/credits.md).
#include "gpu-meshlets/GpuMeshletSoftwareRasterCommon.slang"
#include "gpu-meshlets/GpuTerrainMeshletShared.slang"
#include "planet-surface/PlanetChartProjectionCommon.slang"
#include "visibility-buffer/HiZOcclusionCullCommon.slang"

#ifdef DERIVEAN_DXIL
Sampler2D hiZPyramidTexture : register(t0, space0) : register(s0, space0);
ByteAddressBuffer meshletDescriptors : register(t1, space0);
ByteAddressBuffer inputCandidateMeshlets : register(t2, space0);
RWStructuredBuffer<uint> visibleMeshletIndices : register(u0, space1);
RWStructuredBuffer<uint> occludedCandidateIndices : register(u1, space1);
RWStructuredBuffer<uint> indirectDrawCommands : register(u2, space1);
RWStructuredBuffer<uint> cullCounters : register(u3, space1);
RWStructuredBuffer<uint> softwareVisibleMeshletIndices : register(u4, space1);
ConstantBuffer<GpuTerrainMeshletCullUniforms> cullUniforms : register(b0, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<GpuTerrainMeshletCullUniforms> cullUniforms;
[[vk::binding(1, 0)]] StructuredBuffer<GpuTerrainMeshletDescriptor> meshletDescriptors;
[[vk::binding(2, 0)]] StructuredBuffer<uint> inputCandidateMeshlets;
[[vk::binding(0, 1)]] RWStructuredBuffer<uint> visibleMeshletIndices;
[[vk::binding(1, 1)]] RWStructuredBuffer<uint> occludedCandidateIndices;
[[vk::binding(2, 1)]] RWStructuredBuffer<uint> indirectDrawCommands;
[[vk::binding(3, 1)]] RWStructuredBuffer<uint> cullCounters;
[[vk::binding(4, 1)]] RWStructuredBuffer<uint> softwareVisibleMeshletIndices;
[[vk::binding(0, 0)]] Sampler2D hiZPyramidTexture;
#endif

GpuTerrainMeshletDescriptor loadMeshletDescriptor(uint meshletIndex) {
#ifdef DERIVEAN_DXIL
    return meshletDescriptors.Load<GpuTerrainMeshletDescriptor>(meshletIndex * gpuTerrainMeshletDescriptorByteStride);
#else
    return meshletDescriptors[meshletIndex];
#endif
}

uint loadInputCandidateMeshlet(uint candidateIndex) {
#ifdef DERIVEAN_DXIL
    return inputCandidateMeshlets.Load(candidateIndex * 4u);
#else
    return inputCandidateMeshlets[candidateIndex];
#endif
}

[numthreads(64, 1, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint cullPassMode = cullUniforms.hiZDimensionsAndMode.w;
    const uint workIndex = threadIdentifier.x;
    uint meshletIndex = workIndex;
    if (cullPassMode == gpuTerrainCullModeCameraPassTwoCurrentHiZ) {
        const uint occludedCount = min(cullCounters[0u], cullUniforms.bufferOffsetsAndCounts.x);
        if (workIndex >= occludedCount) {
            return;
        }
        meshletIndex = loadInputCandidateMeshlet(workIndex);
    } else if (workIndex >= cullUniforms.bufferOffsetsAndCounts.x) {
        return;
    }

    const GpuTerrainMeshletDescriptor descriptor = loadMeshletDescriptor(meshletIndex);
    const uint descriptorFlags = descriptor.packedConeElevationAndFlags.w;
    if ((descriptorFlags & gpuTerrainDescriptorFlagActive) == 0u) {
        return;
    }

    const float3 sphereCenterEyeRelative =
        descriptor.projectedBoundingSphere.xyz - cullUniforms.eyeProjectedMetersAndRadius.xyz;
    const float boundingRadiusMeters = descriptor.projectedBoundingSphere.w;

    // 1. Band A horizontal cylindrical inner cutout cull + exact cutout-rim classification so 100% of Rings 1..13
    //    and non-straddling outer Ring 0 meshlets route to the zero-discard Early-Z or Software Rasterizer queues.
    bool straddlesBandACutout = false;
    const float bandACutoutRadiusMeters = cullUniforms.hiZEyeDeltaAndBandACutout.w;
    if (bandACutoutRadiusMeters > 1.0) {
        const float2 meshletCenterChart =
            descriptor.chartOriginEdgeAndRing.xy + float2(descriptor.chartOriginEdgeAndRing.z * 0.5);
        const float2 halfExtent = float2(descriptor.chartOriginEdgeAndRing.z * 0.5);
        const float2 observerChartXZ = cullUniforms.observerChartAndReserved.xz;
        const float2 horizontalDeltaAbsolute = abs(observerChartXZ - meshletCenterChart);
        const float2 farthestDelta = horizontalDeltaAbsolute + halfExtent;
        const float maximumHorizontalChartDistanceMeters = length(farthestDelta);
        if (maximumHorizontalChartDistanceMeters < bandACutoutRadiusMeters - 2.0) {
            return;
        }
        const float2 nearestDelta = max(horizontalDeltaAbsolute - halfExtent, float2(0.0, 0.0));
        const float minimumHorizontalChartDistanceMeters = length(nearestDelta);
        straddlesBandACutout = (minimumHorizontalChartDistanceMeters < bandACutoutRadiusMeters + 1.0);
    }

    // 2. Perspective camera frustum culling.
    if (!isBoundingSphereInsideFrustum(cullUniforms.frustumPlanes, sphereCenterEyeRelative, boundingRadiusMeters)) {
        return;
    }

    // 3. Conservative backface normal-cone culling.
    if (cullUniforms.hiZNearFarAndOptions.z > 0.5) {
        const float coneCutoff = asfloat(descriptor.packedConeElevationAndFlags.y);
        const float centerDistance = length(sphereCenterEyeRelative);
        if (coneCutoff < 0.99 && centerDistance > boundingRadiusMeters * 1.15) {
            const float3 coneAxisUnit = unpackOctahedralNormalSnorm16x2(descriptor.packedConeElevationAndFlags.x);
            if (dot(sphereCenterEyeRelative, coneAxisUnit) >=
                coneCutoff * centerDistance + boundingRadiusMeters) {
                return;
            }
        }
    }

    // 4. 2-Pass Reversed-Z Hi-Z Occlusion Culling.
    if (cullPassMode == gpuTerrainCullModeCameraPassOnePreviousHiZ) {
        const float3 centerPreviousEyeRelative = sphereCenterEyeRelative + cullUniforms.hiZEyeDeltaAndBandACutout.xyz;
        if (isBoundingSphereOccludedByHiZ(hiZPyramidTexture, cullUniforms.hiZViewProjection,
                                          cullUniforms.hiZViewportOriginAndScaleNormalized,
                                          cullUniforms.hiZDimensionsAndMode.xyz, cullUniforms.hiZNearFarAndOptions.x,
                                          centerPreviousEyeRelative, boundingRadiusMeters)) {
            uint occludedSlot = 0u;
            InterlockedAdd(cullCounters[0u], 1u, occludedSlot);
            if (occludedSlot < cullUniforms.bufferOffsetsAndCounts.x) {
                occludedCandidateIndices[occludedSlot] = meshletIndex;
            }
            return;
        }
    } else if (cullPassMode == gpuTerrainCullModeCameraPassTwoCurrentHiZ) {
        if (isBoundingSphereOccludedByHiZ(hiZPyramidTexture, cullUniforms.hiZViewProjection,
                                          cullUniforms.hiZViewportOriginAndScaleNormalized,
                                          cullUniforms.hiZDimensionsAndMode.xyz, cullUniforms.hiZNearFarAndOptions.x,
                                          sphereCenterEyeRelative, boundingRadiusMeters)) {
            return;
        }
    }

    // 5. Two-Queue Screen-Space Classifier (Karis SIGGRAPH 2021): project the tight 8-corner curved chart AABB from
    //    the meshlet descriptor (avoiding bounding-sphere vertical overestimation) to route non-cutout Pass 1
    //    micro-triangle meshlets to the Software Rasterizer indirect dispatch queue (cullCounters[4..7], bounds [16..19]).
    const float maximumTriangleSpanPixels = cullUniforms.hiZNearFarAndOptions.w;
    if (!straddlesBandACutout && cullPassMode != gpuTerrainCullModeCameraPassTwoCurrentHiZ &&
        maximumTriangleSpanPixels > 0.0) {
        const float originWestMeters = descriptor.chartOriginEdgeAndRing.x;
        const float originNorthMeters = descriptor.chartOriginEdgeAndRing.y;
        const float edgeMeters = descriptor.chartOriginEdgeAndRing.z;
        const uint packedElevationBounds = descriptor.packedConeElevationAndFlags.z;
        const float unpackedMinimumElevationMeters = f16tof32(packedElevationBounds & 0xFFFFu);
        const float unpackedMaximumElevationMeters = f16tof32((packedElevationBounds >> 16u) & 0xFFFFu);
        const float minimumElevationPaddingMeters = max(abs(unpackedMinimumElevationMeters) / 1024.0, 0.05);
        const float maximumElevationPaddingMeters = max(abs(unpackedMaximumElevationMeters) / 1024.0, 0.05);
        const float minimumElevationMeters = unpackedMinimumElevationMeters - minimumElevationPaddingMeters;
        const float maximumElevationMeters = unpackedMaximumElevationMeters + maximumElevationPaddingMeters;
        const float planetRadiusMeters = max(cullUniforms.eyeProjectedMetersAndRadius.w, 1.0);
        const float curvatureSagittaMeters = (edgeMeters * edgeMeters) / max(4.0 * planetRadiusMeters, 1.0);
        const float skirtMarginMeters = clamp(edgeMeters * 0.065, 0.75, 450.0);
        const float lowerElevationMeters = minimumElevationMeters - skirtMarginMeters - curvatureSagittaMeters;
        const float upperElevationMeters = maximumElevationMeters + curvatureSagittaMeters;

        float3 cornersEyeRelative[8];
        [unroll]
        for (uint cornerIndex = 0u; cornerIndex < 8u; ++cornerIndex) {
            const float eastMeters = originWestMeters + ((cornerIndex & 1u) != 0u ? edgeMeters : 0.0);
            const float southMeters = originNorthMeters + ((cornerIndex & 2u) != 0u ? edgeMeters : 0.0);
            const float elevationMeters = (cornerIndex & 4u) != 0u ? upperElevationMeters : lowerElevationMeters;
            float3 unusedOutwardUnit;
            const float3 anchorPointMeters = projectPlanetChartPointToAnchorMeters(
                planetRadiusMeters, float2(eastMeters, southMeters), elevationMeters, unusedOutwardUnit);
            cornersEyeRelative[cornerIndex] = anchorPointMeters - cullUniforms.eyeProjectedMetersAndRadius.xyz;
        }
        const uint viewportOriginXPixels = cullUniforms.renderViewportOriginAndExtentPixels.x;
        const uint viewportOriginYPixels = cullUniforms.renderViewportOriginAndExtentPixels.y;
        const uint viewportWidthUnsigned = max(cullUniforms.renderViewportOriginAndExtentPixels.z, 1u);
        const uint viewportHeightUnsigned = max(cullUniforms.renderViewportOriginAndExtentPixels.w, 1u);
        const float viewportOriginX = float(viewportOriginXPixels);
        const float viewportOriginY = float(viewportOriginYPixels);
        const float viewportWidthPixels = float(viewportWidthUnsigned);
        const float viewportHeightPixels = float(viewportHeightUnsigned);
        const MeshletScreenSpaceClassification classification = classifyMeshletBoundingBoxForSoftwareRasterizer(
            cornersEyeRelative, cullUniforms.cullViewProjection, viewportOriginX, viewportOriginY, viewportWidthPixels,
            viewportHeightPixels, cullUniforms.hiZNearFarAndOptions.x, maximumTriangleSpanPixels,
            cullUniforms.observerChartAndReserved.w, true);
        if (classification.routeToSoftwareRasterizer) {
            uint softwareSlot = 0u;
            InterlockedAdd(cullCounters[4u], 1u, softwareSlot);
            if (softwareSlot < cullUniforms.bufferOffsetsAndCounts.x) {
                softwareVisibleMeshletIndices[softwareSlot] = meshletIndex;
            }
            if (softwareSlot == 0u) {
                const uint clearRowGroupsX = max((viewportWidthUnsigned + 1023u) / 1024u, 1u);
                const uint clearRowGroupsY = max(viewportHeightUnsigned, 1u);
                uint previousClearGroupsX = 0u;
                uint previousClearGroupsY = 0u;
                InterlockedMax(cullCounters[12u], clearRowGroupsX, previousClearGroupsX);
                InterlockedMax(cullCounters[13u], clearRowGroupsY, previousClearGroupsY);
                if ((previousClearGroupsX & previousClearGroupsY) == 0xFFFFFFFFu) {
                    return;
                }
            }
            const int viewportMinimumX = int(viewportOriginXPixels);
            const int viewportMinimumY = int(viewportOriginYPixels);
            const int viewportMaximumX = max(viewportMinimumX + int(viewportWidthUnsigned) - 1, viewportMinimumX);
            const int viewportMaximumY = max(viewportMinimumY + int(viewportHeightUnsigned) - 1, viewportMinimumY);
            expandSoftwareRasterScreenBounds(cullCounters, classification, viewportMinimumX, viewportMinimumY,
                                             viewportMaximumX, viewportMaximumY);
            return;
        }
    }

    // Emit into compacted hardware visible list (slot + 0 = NoCutout Early-Z, slot + 1 = Band A cutout rim) & increment
    // num_instances in the matching single-command indirect draw slot.
    const uint targetSlotIndex = cullUniforms.bufferOffsetsAndCounts.z + (straddlesBandACutout ? 1u : 0u);
    const uint indirectCommandBase = targetSlotIndex * 5u;
    const uint visibleListBase = targetSlotIndex * cullUniforms.bufferOffsetsAndCounts.x;
    uint visibleSlot = 0u;
    InterlockedAdd(indirectDrawCommands[indirectCommandBase + 1u], 1u, visibleSlot);
    if (visibleSlot < cullUniforms.bufferOffsetsAndCounts.x) {
        visibleMeshletIndices[visibleListBase + visibleSlot] = meshletIndex;
    }
}
