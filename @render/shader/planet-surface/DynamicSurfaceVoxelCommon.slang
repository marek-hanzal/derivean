#pragma once

struct DynamicSurfaceVoxelBatchUniforms {
    uint firstInstanceOffset;
    uint reservedZero;
    uint reservedOne;
    uint reservedTwo;
};

struct DynamicSurfaceVoxelVertexOutput {
    precise float4 clipPosition : SV_Position;
    float3 surfaceNormal : TEXCOORD0;
    float3 surfaceOffsetFromEyeMeters : TEXCOORD1;
    float3 matteAlbedo : TEXCOORD2;
    float4 emissionRadianceAndTemperature : TEXCOORD3;
    float3 localObjectPositionMeters : TEXCOORD4;
    nointerpolation uint materialSeed : TEXCOORD5;
};
