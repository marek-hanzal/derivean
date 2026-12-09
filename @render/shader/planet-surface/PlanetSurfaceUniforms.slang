#pragma once

#include "space-sky/SpaceSkyLayout.slang"

struct PlanetSurfaceUniforms {
    float4x4 viewProjection;
    float4 eyeMetersAndRadius;
    float4 localSunAndCellsPerSide;
    float4 emissionRadiance;
};

struct PlanetSurfaceVertexOutput {
    float4 clipPosition : SV_Position;
    float3 radialNormal : TEXCOORD0;
};

struct PlanetSurfaceSkyUniforms {
    float4 worldLook;
    float4 worldRight;
    float4 worldUp;
    SpaceSkyLayout layout;
};

struct PlanetSurfaceSkyVertexOutput {
    float4 clipPosition : SV_Position;
    float3 worldRay : TEXCOORD0;
};
