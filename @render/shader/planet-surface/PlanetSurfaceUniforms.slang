#pragma once

#include "space-sky/SpaceSkyLayout.slang"

struct PlanetSurfaceUniforms {
    float4x4 viewProjection;
    float4 eyeMetersAndRadius;
    float4 localSunAndCellsPerSide;
    // x: solar irradiance scale, y: solar daylight enabled (>0.5), z: atmospheric pressure scale, w: scale height (m).
    float4 solarIrradianceAndLightingOptions;
    // xyz: observer position relative to planet center in chart axes (m), w: solar angular radius (rad).
    float4 localObserverAndSolarRadiusRadians;
    uint4 surfaceGrid; // xy: origin in cells, z: cells per meter, w: terrain pass.
    uint4 regionalGeometry; // x: wall offset, y: solar shadow possible, z: mixed roofs, w: transition roofs.
    EclipseGeometry localEclipseGeometry;
    float4 flashlightOriginOffsetAndRangeMeters;
    float4 flashlightDirectionAndPower;
    float4 flashlightConeAndReferenceDistance;
    uint voxelGridVisible;
    uint gapOffset;
    uint heightfieldOffset;
    float cameraExposureScale;
    // x: reference bulk temperature (K), y: quiescent ambient skin temperature (K), z: solidus (K), w: liquidus (K).
    float4 ambientMoltenSkinParameters;
};

struct PlanetSurfaceVertexOutput {
    float4 clipPosition : SV_Position;
    float3 radialNormal : TEXCOORD0;
    float3 materialCoordinatesMeters : TEXCOORD1;
    float4 matteAlbedoAndOcclusion : TEXCOORD2;
    nointerpolation uint materialFaceAxis : TEXCOORD4;
    float4 emissionRadianceAndTemperature : TEXCOORD5;
    float3 surfaceOffsetFromEyeMeters : TEXCOORD6;
    float3 planetCenteredPosition : TEXCOORD7;
};

struct PlanetSurfaceSkyUniforms {
    float4 worldLookAndExposure;
    float4 worldRight;
    float4 worldUp;
    float4 observerPositionMeters;
    // x: surfacePressureScale (0.0 for airless Year-0 world), y: scaleHeightMeters, z: planetRadiusMeters, w: reserved.
    float4 atmosphericShellParameters;
    SpaceSkyLayout layout;
};

struct PlanetSurfaceSkyVertexOutput {
    float4 clipPosition : SV_Position;
    float3 worldRay : TEXCOORD0;
};
