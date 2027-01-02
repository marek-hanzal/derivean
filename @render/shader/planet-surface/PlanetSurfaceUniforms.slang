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
    uint4 surfaceGrid; // xy: origin in cells, z: cells per meter, w: reserved.
    uint4 regionalGeometry; // x: screen-space lighting flags (bit 0 = contact shadows & bent normals, bit 1 = visibility bitmask AO & micro-bounce, bit 2 = Radiance Cascades indirect GI), y: solar eclipse shadow possible, z: store depth after translucent fluid pass, w: clayGeometryMode (1 = active).
    EclipseGeometry localEclipseGeometry;
    float4 flashlightOriginOffsetAndRangeMeters;
    float4 flashlightDirectionAndPower;
    // xyz: innerCosine, outerCosine, referenceDistanceMeters, w: frame-constant valley haze observer normalized height.
    float4 flashlightConeAndReferenceDistance;
    float cameraExposureScale;
    float linearHdrOutput; // > 0.5 selects linear HDR radiance output.
    float maximumPlanetaryReliefMeters; // Authoritative maximum planet topographic relief (m) for horizon march & froxel bounds.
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
    // w lanes pack observer (chartMeters.x, altitudeMeters, chartMeters.y) in chart-local 3D coordinates.
    float4 chartEastWorldAndReserved;
    float4 chartUpWorldAndReserved;
    float4 chartSouthWorldAndReserved;
    OceanWaveFieldUniforms oceanWaveField;
    // x: climaticMoisture [0..1], y: climaticAridity [0..1],
    // z: local valley/basin floor reference elevation (m), w: valley haze vertical scale height (m; 0 disables haze).
    float4 surfaceWeatheringAndValleyHazeParameters;
    // x: landSeasonalOffsetKelvin, y: landDiurnalAndEclipseOffsetKelvin,
    // z: fluidSeasonalOffsetKelvin, w: fluidDiurnalOffsetKelvin.
    float4 surfaceThermalCycleOffsetsKelvin;
    // x: seasonalCryosphereMoistureSupply [0..1], y: surfaceFrostPotential [0..1],
    // z: precipitationSolidFraction [0..1], w: thermalCycleActiveFlag (> 0.5 when active).
    float4 surfaceThermalCycleCryosphere;
    // xy: sheltered prevailing wind (east, south) [m/s], z: upwindWindExposureFraction [0..1],
    // w: overheadSkyExposureFraction [0..1] (#708).
    float4 localWindAndShelterParameters;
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
