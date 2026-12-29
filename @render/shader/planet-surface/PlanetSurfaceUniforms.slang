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
    // x: solar irradiance scale, y: live surface elapsed seconds, z: atmospheric pressure scale, w: scale height (m).
    float4 solarIrradianceAndLightingOptions;
    // xyz: observer position relative to planet center in chart axes (m), w: solar angular radius (rad).
    float4 localObserverAndSolarRadiusRadians;
    uint4 surfaceGrid; // xy: origin in cells, z: cells per meter, w: terrain pass.
    uint4 regionalGeometry; // x: gap offset, y: solar shadow possible, z: heightfield offset, w: uniform/transition roofs.
    EclipseGeometry localEclipseGeometry;
    float4 flashlightOriginOffsetAndRangeMeters;
    float4 flashlightDirectionAndPower;
    float4 flashlightConeAndReferenceDistance;
    float cameraExposureScale;
    float linearHdrOutput; // > 0.5 selects linear HDR radiance output.
    float enableHeightfieldGeomorphing; // > 0.5 enables radial 3D CDLOD vertex geomorphing using chart*.w observer.
    float isShadowDepthPass; // > 0.5 suppresses underwater closing skirts during directional shadow cascades.
    // x: reference initial skin/bulk temperature (K), y: quiescent ambient skin temperature (K),
    // z: skin cooling gate start (K), w: skin cooling gate end (K).
    float4 ambientMoltenSkinParameters;
    // xyz: local Moon unit direction (east, up, south), w: physical dark-adapted lunar irradiance scale.
    float4 localMoonDirectionAndIrradianceScale;
    SurfaceClipmapUniforms surfaceClipmap;
    // xyz: observer surface footprint projectChart(explorer.chartMeters, radius) for rebase-invariant cascade blending,
    // w: lunar eclipse umbra depth in [0.0, 1.0] for coppery-red terrestrial umbra tinting.
    float4 cascadeAnchorSurfacePointAndReserved;
    AtmosphericOpticalUniforms atmosphericOptics;
    // Orthonormal chart-to-world basis vectors (explorer east, up, south) for planetary-coherent cloud shadows.
    // w lanes pack observer (chartMeters.x, altitudeMeters, chartMeters.y) matching UpdateSurfaceChunkStream's 3D metric.
    float4 chartEastWorldAndReserved;
    float4 chartUpWorldAndReserved;
    float4 chartSouthWorldAndReserved;
    OceanWaveFieldUniforms oceanWaveField;
    // x: climaticMoisture [0..1], y: climaticAridity [0..1],
    // z: local valley/basin floor reference elevation (m), w: valley haze vertical scale height (m; 0 disables haze).
    float4 surfaceWeatheringAndValleyHazeParameters;
};

struct PlanetSurfaceVertexOutput {
    float4 clipPosition : SV_Position;
    float3 radialNormal : TEXCOORD0;
    float3 materialCoordinatesMeters : TEXCOORD1;
    float4 matteAlbedoAndOcclusion : TEXCOORD2;
    float2 liquidWaterAndGrainScale : TEXCOORD3;
    // x: authoritative per-vertex molten-plate weight, y: bilinear corner bulk temperature (K),
    // z: bilinear per-vertex glacial blue-ice share, w: skin T (K).
    float4 surfaceThermalAndMeltCrust : TEXCOORD4;
    float3 surfaceOffsetFromEyeMeters : TEXCOORD5;
    float3 planetCenteredPosition : TEXCOORD6;
    float4 surfaceOpticalChannels : TEXCOORD7;
    nointerpolation float4 geologicalStructure : TEXCOORD8;
    float4 surfaceLayerCoverAndCurvature : TEXCOORD9;
    nointerpolation float4 chunkLayerRegimesAndIce : TEXCOORD10;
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
