#pragma once

#include "space-sky/SpaceSkyLayout.slang"

struct PlanetSurfaceUniforms {
    float4x4 viewProjection;
    float4 eyeMetersAndRadius;
    float4 localSunAndCellsPerSide;
    float4 solarIrradianceScaleAndPadding;
    uint4 surfaceGrid; // xy: origin in cells, z: cells per metre, w: terrain pass.
    uint4 regionalGeometry; // x: wall offset, y: solar shadow possible, z: mixed roofs, w: transition roofs. Offsets count float4 words.
    EclipseGeometry localEclipseGeometry;
    uint voxelGridVisible;
    uint gapOffset;
};

struct PlanetSurfaceVertexOutput {
    float4 clipPosition : SV_Position;
    float3 radialNormal : TEXCOORD0;
    float3 materialCoordinatesMeters : TEXCOORD1;
    nointerpolation uint materialFaceAxis : TEXCOORD4;
    nointerpolation float3 emissionRadiance : TEXCOORD5;
    float3 planetCenteredPosition : TEXCOORD7;
};

struct PlanetSurfaceSkyUniforms {
    float4 worldLookAndExposure;
    float4 worldRight;
    float4 worldUp;
    SpaceSkyLayout layout;
};

struct PlanetSurfaceSkyVertexOutput {
    float4 clipPosition : SV_Position;
    float3 worldRay : TEXCOORD0;
};
