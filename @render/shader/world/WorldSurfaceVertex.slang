#pragma once

struct VertexOutput {
    float4 clipPosition : SV_Position;
    float3 normalDirection : TEXCOORD0;
    // Horizon column enthalpy uses the same homogeneous scale as the depth and weights.
    float temperatureKelvinOrHorizonColumnEnthalpy : TEXCOORD1;
    // The globe passes the interpolated physical elevation before applying display relief.
    float elevationOffsetMeters : TEXCOORD2;
    float materialTableIndex : TEXCOORD3;
    float ambientOcclusionFactor : TEXCOORD4;
    float2 cellCoordinate : TEXCOORD5;
    float smoothSurfaceFactor : TEXCOORD6;
    // Surface/horizon positions are in metres. The globe passes display units and the flat map a unit direction.
    float3 surfaceLocalPosition : TEXCOORD7;
    // Horizon draws pass homogeneous Delaunay weights in xyz and column depth in w.
    // Orbital draws pass albedo and emissivity or a diagnostic scalar.
    float4 orbitalOpticsOrHorizonWeightsAndDepth : TEXCOORD8;
    // Local geometry carries its face slot here instead of the horizon material indices.
    nointerpolation uint packedHorizonMaterialIndicesOrSurfaceFaceSlot : TEXCOORD9;
};

static const uint kHorizonMaterialIndexBits = 7u;
static const uint kHorizonMaterialIndexMask = (1u << kHorizonMaterialIndexBits) - 1u;

uint packHorizonMaterialIndices(float3 indices) {
    // The existing material table has 128 slots, including the molten variants.
    const uint3 slots = min(uint3(indices + 0.5), uint3(kHorizonMaterialIndexMask));
    return slots.x | (slots.y << kHorizonMaterialIndexBits) | (slots.z << (2u * kHorizonMaterialIndexBits));
}

uint3 unpackHorizonMaterialIndices(uint packedIndices) {
    return uint3(
        packedIndices & kHorizonMaterialIndexMask,
        (packedIndices >> kHorizonMaterialIndexBits) & kHorizonMaterialIndexMask,
        packedIndices >> (2u * kHorizonMaterialIndexBits)
    );
}
