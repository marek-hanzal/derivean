// Shared constants, node layouts, and frustum helpers for the Unified Adaptive GPU Terrain Quadtree
// (zero rings, zero Band A/B/C cutouts, zero T-junctions via watertight perimeter skirts; strictly <= 250 lines).
#pragma once

#include "gpu-meshlets/GpuTerrainMeshletShared.slang"

static const uint adaptiveTerrainRootGridSide = 8u;
static const uint adaptiveTerrainRootNodeCount = adaptiveTerrainRootGridSide * adaptiveTerrainRootGridSide;
static const uint adaptiveTerrainMaximumLevel = 15u;
static const uint adaptiveTerrainMaximumQueueNodes = 4096u;
static const uint adaptiveTerrainMaximumLeafPatches = 12288u;
static const float adaptiveTerrainMaximumGeometricErrorPixels = 1.20;
static const float adaptiveTerrainDomainHalfExtentMeters = 524288.0;
static const float adaptiveTerrainDomainSpanMeters = adaptiveTerrainDomainHalfExtentMeters * 2.0;

// Matches C++ AdaptiveTerrainQuadtreeNode (16 bytes, std140/std430).
struct AdaptiveTerrainQuadtreeNode {
    // x = originWestMeters, y = originNorthMeters, z = edgeMeters, w = float(level).
    float4 originEdgeAndLevel;
};

// Matches C++ AdaptiveTerrainSubdivideUniforms (160 bytes, 10 x 16B std140).
struct AdaptiveTerrainSubdivideUniforms {
    float4 frustumPlanes[6];
    // xyz = eyeProjectedMeters, w = planetRadiusMeters.
    float4 eyeProjectedAndPlanetRadius;
    // x = focalLengthPixels, y = targetPatchPixels, z = shadowCasterKeepRadiusMeters, w = reserved.
    float4 projectionAndErrorThresholds;
    // x = observerChartEastMeters, y = observerChartSouthMeters, z = observerAltitudeMeters, w = reserved.
    float4 observerChartAndAltitude;
    // x = passMode (0=seed, 1=subdivide, 2=finalize), y = currentLevel, z = maximumLevel, w = nextLevelCapacity.
    uint4 passModeLevelAndLimits;
};

bool isAdaptiveTerrainSphereInsideFrustum(float4 frustumPlanes[6], float3 sphereCenterEyeRelative,
                                          float sphereRadiusMeters) {
    [unroll]
    for (uint planeIndex = 0u; planeIndex < 6u; ++planeIndex) {
        if (dot(frustumPlanes[planeIndex].xyz, sphereCenterEyeRelative) + frustumPlanes[planeIndex].w <
            -sphereRadiusMeters) {
            return false;
        }
    }
    return true;
}
