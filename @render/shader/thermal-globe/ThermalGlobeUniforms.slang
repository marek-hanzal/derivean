#pragma once

#include "space-sky/SpaceSkyLayout.slang"

// Matches PostImpactPlanetResolution.hpp and ThermalGlobeUniforms.hpp.
static const int postImpactPlanetRegionCount = 42;
static const int regionNeighborGroupsPerCell = 2;

struct ThermalGlobeUniforms {
    float4x4 inverseViewProjection;
    float4 cameraPositionAndRadius;
    float4 temperatureEmissivityAndMapCenter;
    float4 mapScaleAndVisibility;
    SpaceSkyLayout spaceSky;
    float4 flatMarkerLocationAndHeading;
    float4 globeMarkerNormalAndDepth;
    float4 globeMarkerHeadingAndProjectionScale;
    float4 projectedGlobeAxis;
    float4 regionalMapOptionsAndMetersPerOrbitalUnit;
    float4 regionalDirections[postImpactPlanetRegionCount];
    float4 regionalColors[postImpactPlanetRegionCount];
    uint4 regionalNeighborGroups[regionNeighborGroupsPerCell * postImpactPlanetRegionCount];
};

struct ThermalGlobeVertexOutput {
    float4 clipPosition : SV_Position;
    float3 worldRay : TEXCOORD0;
    float2 clipCoordinates : TEXCOORD1;
    nointerpolation float3 previewEmissionRadiance : TEXCOORD2;
};
