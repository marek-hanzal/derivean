#pragma once

struct DynamicSurfaceVoxelBatchUniforms {
    uint firstInstanceOffset;
    uint reservedZero;
    uint reservedOne;
    uint reservedTwo;
};

struct DynamicSurfaceVoxelVertexOutput {
    float4 clipPosition : SV_Position;
    float3 surfaceNormal : TEXCOORD0;
    float3 surfaceOffsetFromEyeMeters : TEXCOORD1;
    float3 planetCenteredPosition : TEXCOORD2;
    float3 matteAlbedo : TEXCOORD3;
    float4 emissionRadianceAndTemperature : TEXCOORD4;
    float3 localObjectPositionMeters : TEXCOORD5;
    nointerpolation uint materialSeed : TEXCOORD6;
};
