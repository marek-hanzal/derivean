// Keep position first in both stages so DXIL assigns the same register to the color.
struct OpaqueSurfaceVaryings {
    float4 clipPosition : SV_Position;
    float4 displayColor : TEXCOORD0;
};
