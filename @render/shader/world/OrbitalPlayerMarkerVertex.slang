#pragma once

struct MarkerVertex {
    float4 clipPosition : SV_Position;
    float2 offsetPixels : TEXCOORD0;
    nointerpolation float2 headingPixels : TEXCOORD1;
    nointerpolation float displayPixelScale : TEXCOORD2;
};
