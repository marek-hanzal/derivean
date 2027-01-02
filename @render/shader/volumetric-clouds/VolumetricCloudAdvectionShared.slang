// Shared std140 structures, coordinate mappers, and terrain height/gradient clipmap queries for the toroidal 3D GPU
// volumetric cloud advection & orographic mountain airflow simulation (192x192x32 density + 96x96x16 velocity).
// References: Stam (1999); Schneider (2017, 2023 Nubis) (docs/credits.md).
#pragma once

#include "planet-surface/SurfaceClipmapSampling.slang"

static const uint volumetricCloudDensityGridWidthVoxels = 192u;
static const uint volumetricCloudDensityGridDepthVoxels = 192u;
static const uint volumetricCloudDensityGridHeightVoxels = 32u;
static const uint volumetricCloudVelocityGridWidthVoxels = 96u;
static const uint volumetricCloudVelocityGridDepthVoxels = 96u;
static const uint volumetricCloudVelocityGridHeightVoxels = 16u;
static const uint volumetricCloudMaximumImpulses = 8u;
static const float volumetricCloudGridFullExtentHorizontalMeters = 24576.0;
static const float volumetricCloudGridInverseHorizontalExtent = 1.0 / volumetricCloudGridFullExtentHorizontalMeters;

struct VolumetricCloudAdvectionSamplingUniforms {
    float4 originChartAltitudeAndInverseExtent;
    float4 verticalMetricsAndActiveFlag;
    float4 chartEastWorldAndPlanetRadius;
    float4 chartSouthWorldAndElapsedSeconds;
};

struct VolumetricCloudAdvectionStepUniforms {
    float4 gridOriginChartAndVerticalExtentMeters;
    float4 previousOriginAndStepDeltaSeconds;
    float4 ambientWindAndBootstrapFlag;
    float4 cloudDeckAndMoistureParameters;
    float4 impulseCountClipmapTimeAndRadius;
    float4 chartEastWorldAndReserved;
    float4 chartUpWorldAndReserved;
    float4 chartSouthWorldAndReserved;
    float4 impulseChartPositionAndRadius[volumetricCloudMaximumImpulses];
    float4 impulseVelocityAndVorticity[volumetricCloudMaximumImpulses];
    float4 impulseMoistureAndBuoyancy[volumetricCloudMaximumImpulses];
    SurfaceClipmapUniforms surfaceClipmap;
};

VolumetricCloudAdvectionSamplingUniforms makeInactiveVolumetricCloudAdvectionSamplingUniforms() {
    VolumetricCloudAdvectionSamplingUniforms uniforms;
    uniforms.originChartAltitudeAndInverseExtent = float4(0.0, 0.0, 0.0, 0.0);
    uniforms.verticalMetricsAndActiveFlag = float4(0.0, 6400.0, 0.0, 0.0);
    uniforms.chartEastWorldAndPlanetRadius = float4(1.0, 0.0, 0.0, 6371000.0);
    uniforms.chartSouthWorldAndElapsedSeconds = float4(0.0, 0.0, 1.0, 0.0);
    return uniforms;
}

// Samples authoritative SurfaceLightingClipmap elevation [m] and central-difference terrain slope (dh/dEast, dh/dSouth)
// from Rings 1..3 via C2 quintic radial ring blending so square clipmap ring borders never appear over alpine peaks.
bool sampleAdvectionTerrainElevationAndSlope(
    Sampler2DArray heightEmissionClipmap, SurfaceClipmapUniforms surfaceClipmap, float2 chartMeters,
    float probeSpanMeters, out float terrainElevationMetersOut, out float2 terrainSlopeOut
) {
    terrainElevationMetersOut = -1.0e5;
    terrainSlopeOut = float2(0.0, 0.0);
    bool centerValid = false;
    const float centerElevation = sampleRadiallyBlendedClipmapElevation(
        heightEmissionClipmap, surfaceClipmap, chartMeters, 1, centerValid
    );
    if (!centerValid) {
        return false;
    }
    terrainElevationMetersOut = centerElevation;
    const float sampleStepMeters = max(probeSpanMeters, 192.0);
    bool eastValid = false;
    bool westValid = false;
    bool southValid = false;
    bool northValid = false;
    const float eastHeight = sampleRadiallyBlendedClipmapElevation(
        heightEmissionClipmap, surfaceClipmap, chartMeters + float2(sampleStepMeters, 0.0), 1, eastValid
    );
    const float westHeight = sampleRadiallyBlendedClipmapElevation(
        heightEmissionClipmap, surfaceClipmap, chartMeters - float2(sampleStepMeters, 0.0), 1, westValid
    );
    const float southHeight = sampleRadiallyBlendedClipmapElevation(
        heightEmissionClipmap, surfaceClipmap, chartMeters + float2(0.0, sampleStepMeters), 1, southValid
    );
    const float northHeight = sampleRadiallyBlendedClipmapElevation(
        heightEmissionClipmap, surfaceClipmap, chartMeters - float2(0.0, sampleStepMeters), 1, northValid
    );
    const float inverseTwoSteps = 0.5 / max(sampleStepMeters, 1.0);
    terrainSlopeOut.x = (eastValid && westValid) ? ((eastHeight - westHeight) * inverseTwoSteps) : 0.0;
    terrainSlopeOut.y = (southValid && northValid) ? ((southHeight - northHeight) * inverseTwoSteps) : 0.0;
    return true;
}

struct VolumetricCloudColumnFrame {
    float2 normalizedHorizontalPosition;
    float2 gridOriginChart;
    float baseAltitudeMeters;
    float verticalExtentMeters;
    float inverseVerticalExtent;
    float2 voxelChartEastSouth;
    float stepDeltaSeconds;
    bool bootstrapGrid;
    float2 previousOrigin;
    float previousBaseAltitude;
    uint activeImpulseCount;
};

VolumetricCloudColumnFrame buildVolumetricCloudColumnFrame(
    VolumetricCloudAdvectionStepUniforms stepUniforms, uint2 columnCoordinate, uint gridWidthVoxels, uint gridDepthVoxels
) {
    VolumetricCloudColumnFrame frame;
    frame.normalizedHorizontalPosition =
        (float2(columnCoordinate) + float2(0.5, 0.5)) / float2(float(gridWidthVoxels), float(gridDepthVoxels));
    frame.gridOriginChart = stepUniforms.gridOriginChartAndVerticalExtentMeters.xy;
    frame.baseAltitudeMeters = stepUniforms.gridOriginChartAndVerticalExtentMeters.z;
    frame.verticalExtentMeters = max(stepUniforms.gridOriginChartAndVerticalExtentMeters.w, 100.0);
    frame.inverseVerticalExtent = 1.0 / frame.verticalExtentMeters;
    frame.voxelChartEastSouth =
        frame.gridOriginChart + frame.normalizedHorizontalPosition * volumetricCloudGridFullExtentHorizontalMeters;
    frame.stepDeltaSeconds = clamp(stepUniforms.previousOriginAndStepDeltaSeconds.w, 1.0e-4, 0.25);
    frame.bootstrapGrid = stepUniforms.ambientWindAndBootstrapFlag.w > 0.5;
    frame.previousOrigin = stepUniforms.previousOriginAndStepDeltaSeconds.xy;
    frame.previousBaseAltitude = stepUniforms.previousOriginAndStepDeltaSeconds.z;
    frame.activeImpulseCount =
        min(uint(max(stepUniforms.impulseCountClipmapTimeAndRadius.x, 0.0) + 0.5), volumetricCloudMaximumImpulses);
    return frame;
}

float evaluateCloudImpulseGaussianWeight(
    float3 voxelPositionMeters, float4 positionAndRadius, out float3 deltaMetersOut, out float radiusMetersOut
) {
    radiusMetersOut = max(positionAndRadius.w, 10.0);
    deltaMetersOut = voxelPositionMeters - positionAndRadius.xyz;
    const float normalizedDistanceSquared = dot(deltaMetersOut, deltaMetersOut) / (radiusMetersOut * radiusMetersOut);
    return (normalizedDistanceSquared < 6.25) ? exp(-normalizedDistanceSquared) : 0.0;
}
