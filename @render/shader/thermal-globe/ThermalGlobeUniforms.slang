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
    // Columns, panel width, colors, survey (0 none, 1 faults, 2 plates, 3 relief, 4 magma or lava).
    uint4 regionalGridCounts;
};

struct ThermalGlobeVertexOutput {
    float4 clipPosition : SV_Position;
    float3 worldRay : TEXCOORD0;
    float2 clipCoordinates : TEXCOORD1;
};
