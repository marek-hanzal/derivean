// GPU-Driven Band B/C Meshlet Culling (Frustum + Backface Normal Cone + Band A Inner Cutout + 2-Pass Reversed-Z Hi-Z
// Occlusion Culling) emitting EXACTLY ONE compacted SDL_GPUIndexedIndirectDrawCommand (draw_count=1, first_instance=0).
// References: Greene, Kass & Miller (1993); Haar & Aaltonen (2015) (docs/credits.md).
#include "gpu-meshlets/GpuTerrainMeshletShared.slang"
#include "visibility-buffer/HiZOcclusionCullCommon.slang"

#ifdef DERIVEAN_DXIL
Sampler2D hiZPyramidTexture : register(t0, space0) : register(s0, space0);
ByteAddressBuffer meshletDescriptors : register(t1, space0);
ByteAddressBuffer inputCandidateMeshlets : register(t2, space0);
RWStructuredBuffer<uint> visibleMeshletIndices : register(u0, space1);
RWStructuredBuffer<uint> occludedCandidateIndices : register(u1, space1);
RWStructuredBuffer<uint> indirectDrawCommands : register(u2, space1);
RWStructuredBuffer<uint> cullCounters : register(u3, space1);
ConstantBuffer<GpuTerrainMeshletCullUniforms> cullUniforms : register(b0, space2);
#else
ConstantBuffer<GpuTerrainMeshletCullUniforms> cullUniforms;
StructuredBuffer<GpuTerrainMeshletDescriptor> meshletDescriptors;
StructuredBuffer<uint> inputCandidateMeshlets;
RWStructuredBuffer<uint> visibleMeshletIndices;
RWStructuredBuffer<uint> occludedCandidateIndices;
RWStructuredBuffer<uint> indirectDrawCommands;
RWStructuredBuffer<uint> cullCounters;
Sampler2D hiZPyramidTexture;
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
    //    and non-straddling outer Ring 0 meshlets route to the zero-discard Early-Z indirect draw slot.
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

    // Emit into compacted visible list (slot + 0 = NoCutout Early-Z, slot + 1 = Band A cutout rim) & increment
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
