#pragma once

// Exact 64-byte Pass 2 water uniform block mirrored bit-for-bit in
// @render/src/planet-surface/schema/PlanetWaterPassUniforms.hpp (bound at uniform slot 1).
struct PlanetWaterPassUniforms {
    // xy: viewport origin in render-target pixels, zw: inverse depth/opaque copy size (1 / width, 1 / height).
    float4 viewportOriginAndInverseDepthSize;
    // x: nearPlaneMeters, y: farPlaneMeters, z: useLinearHdrPipeline (> 0.5), w: hasOpaqueSceneCopies (> 0.5).
    float4 projectionNearFarAndOutputFlags;
    // xyz: normalized camera look direction in chart coordinates, w: reserved (0.0).
    float4 cameraLookChartAndReserved;
    // x: record offset words in surfaceGeometry storage buffer, y: viewportWidthPixels (0 -> full target),
    // z: viewportHeightPixels (0 -> full target), w: geometry mode (0 = continuous heightfield, 1 = 3D voxel roof,
    // 2 = 3D translucent vertical water wall).
    uint4 waterGeometryOffsets;
};

struct PlanetWaterSurfaceVertexOutput {
    float4 clipPosition : SV_Position;
    float3 surfaceNormalChart : TEXCOORD0;
    float3 surfaceCoordinatesMeters : TEXCOORD1;
    float3 surfaceOffsetFromEyeMeters : TEXCOORD2;
    float3 planetCenteredPosition : TEXCOORD3;
    // x: breakingWhitecapFoamFraction, y: waterPresenceWeight, z: shorelineContactOcclusion, w: opticalDepthHintMeters.
    float4 waterAttributes : TEXCOORD4;
    // x: localWaveExposure, y: voxelDetailWeight (1 = crisp 3D voxel, 0 = continuous heightfield),
    // z: verticalWallWeight (1 = translucent vertical water wall, 0 = horizontal top face), w: reserved.
    float4 waterVoxelParameters : TEXCOORD5;
    nointerpolation uint waterFaceAxis : TEXCOORD6;
};
