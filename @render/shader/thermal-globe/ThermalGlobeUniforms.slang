#pragma once

struct ThermalGlobeUniforms {
    float4x4 inverseViewProjection;
    float4 cameraPositionAndRadius;
    float4 temperatureEmissivityAndMapCenter;
    float4 mapScaleAndVisibility;
};

struct ThermalGlobeVertexOutput {
    float4 clipPosition : SV_Position;
    float3 worldRay : TEXCOORD0;
    float2 clipCoordinates : TEXCOORD1;
    nointerpolation float3 linearEmissionColor : TEXCOORD2;
};
