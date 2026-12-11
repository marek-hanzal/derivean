#pragma once

#include "space-sky/SpaceSkyLayout.slang"

// Matches GlobeVoronoiCellRecord.hpp, GlobeDelaunayTriangleRecord.hpp, GlobeHierarchyNodeRecord.hpp,
// and ThermalGlobeUniforms.hpp.
struct GlobeVoronoiCellRecord {
    float4 directionAndAngularRadius;
    uint4 neighborCellsLow;
    uint4 neighborCellsHighAndCount;
};

struct GlobeDelaunayTriangleRecord {
    uint4 vertexIndicesAndPadding;
    uint4 neighborTriangleIndicesAndPadding;
};

struct GlobeHierarchyNodeRecord {
    float4 centroidAndLeafFlag;
    uint4 childOrLeafIndices;
};

struct ThermalGlobeUniforms {
    float4x4 inverseViewProjection;
    float4 cameraPositionAndRadius;
    float4 mapCenterRadians;
    float4 mapScaleAndVisibility;
    SpaceSkyLayout spaceSky;
    float4 flatMarkerLocationAndHeading;
    float4 globeMarkerNormalAndDepth;
    float4 globeMarkerHeadingAndProjectionScale;
    float4 projectedGlobeAxis;
    float4 regionalMapOptionsAndMetersPerOrbitalUnit;
    uint4 regionalGridCounts;
    uint4 rootHierarchyNodeIndices[5];
};

struct ThermalGlobeVertexOutput {
    float4 clipPosition : SV_Position;
    float3 worldRay : TEXCOORD0;
    float2 clipCoordinates : TEXCOORD1;
};
