#include "voxel-render/VoxelPassVaryings.slang"

struct VoxelPassCamera {
    float4 focusOffsetAndVoxelEdge;
    float4 horizontalClip;
    float4 verticalClip;
    float4 depthClip;
};

[[vk::binding(0, 1)]] ConstantBuffer<VoxelPassCamera> voxelCamera : register(b0, space1);

#include "voxel-render/VoxelCorner.slang"

[shader("vertex")]
VoxelPassVaryings vertexMain(VoxelFaceInstance input, uint vertexOrdinal : SV_VertexID) {
    const float3 cornerMeters = voxelCorner(input, vertexOrdinal, voxelCamera.focusOffsetAndVoxelEdge.w);
    const float3 fromFocus = cornerMeters - voxelCamera.focusOffsetAndVoxelEdge.xyz;
    const float4 point = float4(fromFocus, 1);
    VoxelPassVaryings output;
    output.clipPosition = float4(dot(voxelCamera.horizontalClip, point), dot(voxelCamera.verticalClip, point),
                                 dot(voxelCamera.depthClip, point), 1);
    output.faceAndMaterial = input.faceAndMaterial;
    output.positionMeters = cornerMeters;
    return output;
}
