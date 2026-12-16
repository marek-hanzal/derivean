#pragma once

struct DynamicSurfaceVoxelVertexOutput {
    float4 clipPosition : SV_Position;
    float3 surfaceNormal : TEXCOORD0;
    float3 surfaceOffsetFromEyeMeters : TEXCOORD1;
    float3 planetCenteredPosition : TEXCOORD2;
    float4 matteAlbedoAndSeed : TEXCOORD3;
    float4 emissionRadianceAndTemperature : TEXCOORD4;
    float2 localFaceUv : TEXCOORD5;
    nointerpolation uint faceAxis : TEXCOORD6;
};
