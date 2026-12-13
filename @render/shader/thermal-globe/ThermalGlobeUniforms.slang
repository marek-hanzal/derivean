#pragma once

#include "space-sky/SpaceSkyLayout.slang"

// Matches ThermalGlobeUniforms.hpp.
struct ThermalGlobeUniforms {
    float4x4 clipToRay;
    float4 cameraPositionAndRadius;
    float4 mapCenterRadiansAndHeightBoundsMeters;
    float4 mapScaleAndVisibility;
    SpaceSkyLayout spaceSky;
    float4 flatMarkerLocationAndHeading;
    float4 globeMarkerNormalAndDepth;
    float4 globeMarkerHeadingAndProjectionScale;
    float4 projectedGlobeAxis;
    float4 regionalMapOptionsAndMetersPerOrbitalUnit;
    uint4 regionalGridCounts;
};

struct ThermalGlobeVertexOutput {
    float4 clipPosition : SV_Position;
    float3 worldRay : TEXCOORD0;
    float2 clipCoordinates : TEXCOORD1;
};
