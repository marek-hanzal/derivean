struct VoxelFaceInstance {
    [[vk::location(0)]] float3 lowerCornerMeters : TEXCOORD0;
    [[vk::location(1)]] uint faceAndMaterial : TEXCOORD1;
};

float3 voxelCorner(VoxelFaceInstance input, uint vertexOrdinal, float edgeMeters) {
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
    return input.lowerCornerMeters + cornerOffset * edgeMeters;
}
