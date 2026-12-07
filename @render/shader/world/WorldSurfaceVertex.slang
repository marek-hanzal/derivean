#pragma once

struct VertexOutput {
    float4 clipPosition : SV_Position;
    float3 normalDirection : TEXCOORD0;
    float temperatureKelvin : TEXCOORD1;
    float elevationOffsetMeters : TEXCOORD2;
    float materialTableIndex : TEXCOORD3;
    float ambientOcclusionFactor : TEXCOORD4;
    float2 cellCoordinate : TEXCOORD5;
    float smoothSurfaceFactor : TEXCOORD6;
    float3 surfaceLocalPosition : TEXCOORD7;
    // Horizon draws pass homogeneous Delaunay weights in xyz. Orbital draws pass optics or diagnostics.
    float4 orbitalColorAndEmissivityOrHorizonWeights : TEXCOORD8;
    nointerpolation uint packedHorizonMaterialIndices : TEXCOORD9;
};

static const uint kHorizonMaterialIndexBits = 7u;
static const uint kHorizonMaterialIndexMask = (1u << kHorizonMaterialIndexBits) - 1u;

uint packHorizonMaterialIndices(float3 indices) {
    // The existing material table has 128 slots, including the molten variants.
    const uint3 slots = min(uint3(indices + 0.5), uint3(kHorizonMaterialIndexMask));
    return slots.x | (slots.y << kHorizonMaterialIndexBits) | (slots.z << (2u * kHorizonMaterialIndexBits));
}

uint selectHorizonMaterialIndex(float3 weights, uint packedIndices) {
    const uint firstSlot = packedIndices & kHorizonMaterialIndexMask;
    const uint secondSlot = (packedIndices >> kHorizonMaterialIndexBits) & kHorizonMaterialIndexMask;
    const uint thirdSlot = packedIndices >> (2u * kHorizonMaterialIndexBits);
    // Keep this categorical rule in sync with InspectPlanetState.cpp.
    const float greatestWeight = max(weights.x, max(weights.y, weights.z));
    uint selectedSlot = weights.x == greatestWeight ? firstSlot : kHorizonMaterialIndexMask;
    if (weights.y == greatestWeight) selectedSlot = min(selectedSlot, secondSlot);
    if (weights.z == greatestWeight) selectedSlot = min(selectedSlot, thirdSlot);
    return selectedSlot;
}
