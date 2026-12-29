// Shared GPU instance uniform block, vertex-to-fragment payload, and deterministic seed helpers for
// hardware-instanced procedural micro-clutter (categories 1U..6U).
#pragma once

#include "planet-surface/PlanetSurfaceUniforms.slang"

struct ArchetypeInstanceBatchUniforms {
    uint firstInstanceOffset;
    uint categoryCode;
    float observerChartEastMeters;
    float observerChartSouthMeters;
    float observerAltitudeMeters;
    float reservedZero;
    float reservedOne;
    float reservedTwo;
};

struct ArchetypeInstanceVertexOutput {
    precise float4 clipPosition : SV_Position;
    float3 worldCurvedNormal : TEXCOORD0;
    float3 localObjectPositionMeters : TEXCOORD1;
    float3 surfaceOffsetFromEyeMeters : TEXCOORD2;
    // xyz: authoritative linear RGB albedo, w: roughness (constant per instance).
    nointerpolation float4 linearAlbedoAndRoughness : TEXCOORD3;
    // x: temperatureKelvin, y: vertexHeightFraction [0..1], z: localAmbientOcclusion [0..1], w: anchorElevationMeters.
    float4 thermalHeightAndOcclusion : TEXCOORD4;
    nointerpolation float2 chartPositionMeters : TEXCOORD5;
    nointerpolation uint categoryCode : TEXCOORD6;
    nointerpolation uint deterministicSeed : TEXCOORD7;
};

float evaluateInstanceHashUnitFloat(uint seedBits, uint saltBits) {
    uint state = (seedBits ^ saltBits) * 747796405u + 2891336453u;
    const uint word = ((state >> ((state >> 28u) + 4u)) ^ state) * 277803737u;
    const uint hashed = (word >> 22u) ^ word;
    return float(hashed & 0x00FFFFFFu) * (1.0 / 16777216.0);
}
