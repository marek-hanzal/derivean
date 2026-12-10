#pragma once

#include "space-sky/SpaceSkyLayout.slang"

struct SurfaceVoxelFace {
    float4 footprintMeters;
    float4 elevationsAndMaterial;
};

struct PlanetSurfaceUniforms {
    float4x4 viewProjection;
    float4 eyeMetersAndRadius;
    float4 localSunAndCellsPerSide;
    float4 emissionRadianceAndSolarIrradianceScale;
    uint4 surfaceGrid; // xy: origin in cells, z: cells per metre, w: voxel face pass.
    float4 heatingPatchEast;
    float4 heatingPatchSouth;
    float4 heatingPatchUp;
    float4 heatingPatchOrigin;
    float4 patchGeometry; // Width, half extent, reserved, columns per side.
    float4 patchColumns[9]; // Emission and occupied top.
    float4 liquidFixtureEmission;
    SurfaceVoxelFace voxelFaces[75];
    uint4 regionalGeometry; // x: wall offset, y: reserved, z: mixed roofs, w: transition roofs. Offsets count float4 words.
    uint voxelGridVisible;
    uint firstFixtureFaceIndex;
    float fixtureLayersPerMeter;
    float4 fixtureCellEmissions[16];
    EclipseGeometry localEclipseGeometry;
};

struct PlanetSurfaceVertexOutput {
    float4 clipPosition : SV_Position;
    float3 radialNormal : TEXCOORD0;
    float3 materialCoordinatesMeters : TEXCOORD1;
    float3 heatingCoordinates : TEXCOORD2; // East and south numerators and gnomonic denominator.
    nointerpolation float materialRegion : TEXCOORD3;
    nointerpolation uint materialFaceAxis : TEXCOORD4;
    nointerpolation float terrainElevation : TEXCOORD5;
    nointerpolation float materialLayersPerMeter : TEXCOORD6;
    float solarAltitudeSine : TEXCOORD7;
    float3 planetCenteredPosition : TEXCOORD8;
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
