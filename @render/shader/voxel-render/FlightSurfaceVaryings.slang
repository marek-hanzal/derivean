struct FlightSurfaceVaryings {
    float4 clipPosition : SV_Position;
    float3 fromEye : TEXCOORD0;
    nointerpolation float3 outward : TEXCOORD1;
    nointerpolation float4 reflectanceAndRoughness : TEXCOORD2;
    nointerpolation float4 emissionAndGloss : TEXCOORD3;
    nointerpolation uint sourcePoint : TEXCOORD4;
};
