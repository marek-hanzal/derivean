// Shared vertex-to-fragment interface and bit-exact 28-bit safe-float material unpacking for GPU-instanced
// geological surface clutter (boulders, talus blocks, river cobbles, cliff slabs, and rooted pebble clusters).
#pragma once

struct SurfaceClutterBatchUniforms {
    uint baseVertexOffset;
    uint firstInstanceOffset;
    uint reservedZero;
    uint reservedOne;
};

struct SurfaceClutterVertexOutput {
    float4 clipPosition : SV_Position;
    float3 surfaceOffsetFromEyeMeters : TEXCOORD0;
    float3 planetCenteredPosition : TEXCOORD1;
    float3 radialNormal : TEXCOORD2;
    float4 chartAndBasalContact : TEXCOORD3;
    float4 objectLocalMetersAndScale : TEXCOORD4;
    float3 localRockNormal : TEXCOORD5;
    nointerpolation float packedMaterialSafeFloat : TEXCOORD6;
};

struct UnpackedSurfaceClutterMaterial {
    float3 mineralAlbedoRgb;
    float snowCoverFraction;
    float wetnessFraction;
    float detailLayerIndex;
    float collarFraction;
    float collarMode;
};

UnpackedSurfaceClutterMaterial unpackSurfaceClutterMaterial(float packedSafeFloat) {
    const uint bits = asuint(packedSafeFloat);
    const float3 encodedAlbedo =
        float3(float(bits & 31u), float((bits >> 5u) & 31u), float((bits >> 10u) & 31u)) * (1.0 / 31.0);
    UnpackedSurfaceClutterMaterial material;
    material.mineralAlbedoRgb = encodedAlbedo * encodedAlbedo;
    material.snowCoverFraction = float((bits >> 15u) & 15u) * (1.0 / 15.0);
    material.wetnessFraction = float((bits >> 19u) & 7u) * (1.0 / 7.0);
    material.detailLayerIndex = float((bits >> 22u) & 3u);
    material.collarFraction = float((bits >> 24u) & 7u) * (1.0 / 7.0);
    material.collarMode = float((bits >> 27u) & 1u);
    return material;
}
