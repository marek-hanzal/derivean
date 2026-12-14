#include "voxel-render/VoxelPassVaryings.slang"

struct VoxelPassCamera {
    float4 focusOffsetAndVoxelEdge;
    float4 horizontalClip;
    float4 verticalClip;
    float4 depthClip;
};

[[vk::binding(0, 1)]] ConstantBuffer<VoxelPassCamera> voxelCamera : register(b0, space1);

struct VoxelFaceInstance {
    [[vk::location(0)]] float3 lowerCornerMeters : TEXCOORD0;
    [[vk::location(1)]] uint faceAndMaterial : TEXCOORD1;
};

[shader("vertex")]
VoxelPassVaryings vertexMain(VoxelFaceInstance input, uint vertexOrdinal : SV_VertexID) {
    static const float2 corners[] = {
        float2(0, 0), float2(1, 0), float2(1, 1),
        float2(0, 0), float2(1, 1), float2(0, 1),
    };
    const uint faceOrdinal = input.faceAndMaterial & 7;
    const uint axis = faceOrdinal >> 1;
    const float2 faceCorner = corners[vertexOrdinal];
    float3 cornerOffset;
    cornerOffset[axis] = float(faceOrdinal & 1);
    cornerOffset[(axis + 1) % 3] = faceCorner.x;
    cornerOffset[(axis + 2) % 3] = faceCorner.y;
    // Form the same lattice corner for both incident faces before subtracting the camera.
    const float3 cornerMeters = input.lowerCornerMeters + cornerOffset * voxelCamera.focusOffsetAndVoxelEdge.w;
    const float3 fromFocus = cornerMeters - voxelCamera.focusOffsetAndVoxelEdge.xyz;
    const float4 point = float4(fromFocus, 1);
    VoxelPassVaryings output;
    output.clipPosition = float4(dot(voxelCamera.horizontalClip, point), dot(voxelCamera.verticalClip, point),
                                 dot(voxelCamera.depthClip, point), 1);
    output.faceAndMaterial = input.faceAndMaterial;
    return output;
}
