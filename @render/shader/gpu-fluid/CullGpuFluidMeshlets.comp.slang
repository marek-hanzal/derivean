// GPU Compute Frustum + Reversed-Z Hi-Z Occlusion Culler for GPU Fluid Meshlets (translucent water & opaque fluid),
// emitting EXACTLY ONE compacted SDL_GPUIndexedIndirectDrawCommand (draw_count = 1, first_instance = 0) per fluid pass.
#include "gpu-fluid/GpuFluidMeshletShared.slang"
#include "visibility-buffer/HiZOcclusionCullCommon.slang"

#ifdef DERIVEAN_DXIL
Sampler2D hiZPyramidTexture : register(t0, space0) : register(s0, space0);
ByteAddressBuffer fluidMeshletDescriptors : register(t1, space0);
RWStructuredBuffer<uint> visibleFluidMeshletIndices : register(u0, space1);
RWStructuredBuffer<uint> indirectDrawCommands : register(u1, space1);
ConstantBuffer<GpuFluidMeshletCullUniforms> cullUniforms : register(b0, space2);
#else
ConstantBuffer<GpuFluidMeshletCullUniforms> cullUniforms;
StructuredBuffer<GpuFluidMeshletDescriptor> fluidMeshletDescriptors;
RWStructuredBuffer<uint> visibleFluidMeshletIndices;
RWStructuredBuffer<uint> indirectDrawCommands;
Sampler2D hiZPyramidTexture;
#endif

GpuFluidMeshletDescriptor loadFluidDescriptor(uint meshletIndex) {
#ifdef DERIVEAN_DXIL
    return fluidMeshletDescriptors.Load<GpuFluidMeshletDescriptor>(meshletIndex * 48u);
#else
    return fluidMeshletDescriptors[meshletIndex];
#endif
}

[numthreads(64, 1, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint meshletIndex = threadIdentifier.x;
    if (meshletIndex >= cullUniforms.bufferOffsetsAndCounts.x) {
        return;
    }
    const GpuFluidMeshletDescriptor descriptor = loadFluidDescriptor(meshletIndex);
    const uint targetKind = cullUniforms.hiZDimensionsAndTargetKind.w;
    if (descriptor.fluidKindAndFlags.x != targetKind) {
        return;
    }

    const float3 sphereCenterEyeRelative =
        descriptor.projectedBoundingSphere.xyz - cullUniforms.eyeProjectedMetersAndRadius.xyz;
    const float boundingRadiusMeters = descriptor.projectedBoundingSphere.w;
    if (!isBoundingSphereInsideFrustum(cullUniforms.frustumPlanes, sphereCenterEyeRelative, boundingRadiusMeters)) {
        return;
    }
    if (cullUniforms.hiZNearFarAndOptions.z > 0.5 &&
        isBoundingSphereOccludedByHiZ(hiZPyramidTexture, cullUniforms.hiZViewProjection,
                                      cullUniforms.hiZViewportOriginAndScaleNormalized,
                                      cullUniforms.hiZDimensionsAndTargetKind.xyz, cullUniforms.hiZNearFarAndOptions.x,
                                      sphereCenterEyeRelative, boundingRadiusMeters)) {
        return;
    }

    const uint indirectCommandBase = cullUniforms.bufferOffsetsAndCounts.z * 5u;
    if (targetKind == gpuFluidKindTranslucent) {
        indirectDrawCommands[indirectCommandBase + 0u] = gpuTerrainMeshletSurfaceIndexCount;
    }
    uint visibleSlot = 0u;
    InterlockedAdd(indirectDrawCommands[indirectCommandBase + 1u], 1u, visibleSlot);
    if (visibleSlot < cullUniforms.bufferOffsetsAndCounts.x) {
        visibleFluidMeshletIndices[cullUniforms.bufferOffsetsAndCounts.y + visibleSlot] = meshletIndex;
    }
}
