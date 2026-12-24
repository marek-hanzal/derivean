#pragma once

#include "space-sky/SpaceSkyLayout.slang"
#include "world/AtmosphericOpticalUniforms.slang"
#include "world/OceanWaveFieldUniforms.slang"

struct SurfaceClipmapUniforms {
    // Per ring: (minimumValidEastMeters, minimumValidSouthMeters, maximumValidEastMeters, maximumValidSouthMeters).
    float4 ringValidBoundsMeters[4];
    // Per ring: (inverseRingExtentPerMeter, texelSpacingMeters, baseElevationMeters, ringActiveFlag).
    float4 ringMetrics[4];
};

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
    // x: reference initial skin/bulk temperature (K), y: quiescent ambient skin temperature (K),
    // z: skin cooling gate start (K), w: skin cooling gate end (K).
    float4 ambientMoltenSkinParameters;
    // xyz: local Moon unit direction (east, up, south), w: physical dark-adapted lunar irradiance scale.
    float4 localMoonDirectionAndIrradianceScale;
    SurfaceClipmapUniforms surfaceClipmap;
    // x: geomorph start distance (m), y: geomorph end distance (m), z: linear HDR radiance output (>0.5), w: reserved.
    float4 geomorphAndOutputParameters;
    // xyz: observer surface footprint projectChart(explorer.chartMeters, radius) for rebase-invariant cascade blending,
    // w: lunar eclipse umbra depth in [0.0, 1.0] for coppery-red terrestrial umbra tinting.
    float4 cascadeAnchorSurfacePointAndReserved;
    AtmosphericOpticalUniforms atmosphericOptics;
    // Orthonormal chart-to-world basis vectors (explorer east, up, south) for planetary-coherent cloud shadows.
    float4 chartEastWorldAndReserved;
    float4 chartUpWorldAndReserved;
    float4 chartSouthWorldAndReserved;
    OceanWaveFieldUniforms oceanWaveField;
};

struct PlanetSurfaceVertexOutput {
    float4 clipPosition : SV_Position;
    float3 radialNormal : TEXCOORD0;
    float3 materialCoordinatesMeters : TEXCOORD1;
    float4 matteAlbedoAndOcclusion : TEXCOORD2;
    float2 liquidWaterAndGrainScale : TEXCOORD3;
    nointerpolation uint materialFaceAxis : TEXCOORD4;
    float4 emissionRadianceAndTemperature : TEXCOORD5;
    float3 surfaceOffsetFromEyeMeters : TEXCOORD6;
    float3 planetCenteredPosition : TEXCOORD7;
    float4 surfaceOpticalChannels : TEXCOORD8;
};

struct PlanetSurfaceSkyUniforms {
    float4 worldLookAndExposure;
    // xyz: screen right basis vector, w: physical dark-adapted lunar display irradiance scale for night clouds.
    float4 worldRight;
    // xyz: screen up basis vector, w: lunar eclipse umbra depth in [0.0, 1.0] for umbral coppery-red cloud tint.
    float4 worldUp;
    // xyz: observer position relative to planet center (m), w: minimum solid-terrain occluder radius (m, <= planetRadius).
    float4 observerPositionMeters;
    // x: surfacePressureScale (0.0 for airless Year-0 world), y: scaleHeightMeters, z: planetRadiusMeters,
    // w: linear HDR radiance output (>0.5).
    float4 atmosphericShellParameters;
    SpaceSkyLayout layout;
    AtmosphericOpticalUniforms atmosphericOptics;
};

struct PlanetSurfaceSkyVertexOutput {
    float4 clipPosition : SV_Position;
    float3 worldRay : TEXCOORD0;
};
