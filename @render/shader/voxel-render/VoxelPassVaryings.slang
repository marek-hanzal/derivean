struct VoxelPassVaryings {
    float4 clipPosition : SV_Position;
    nointerpolation uint faceAndMaterial : TEXCOORD0;
    float3 positionMeters : TEXCOORD1;
};

float3 voxelFaceNormal(uint faceOrdinal) {
    float3 normal = float3(0, 0, 0);
    normal[faceOrdinal >> 1] = (faceOrdinal & 1) != 0 ? 1 : -1;
    return normal;
}
