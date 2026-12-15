struct FlightVoxelVaryings {
    float4 clipPosition : SV_Position;
    nointerpolation uint faceAndMaterial : TEXCOORD0;
    float3 fromEye : TEXCOORD1;
};
