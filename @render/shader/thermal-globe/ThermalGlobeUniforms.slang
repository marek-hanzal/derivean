#pragma once

#include "space-sky/SpaceSkyLayout.slang"
#include "world/AtmosphericOpticalUniforms.slang"

// Matches GlobeVoronoiCellRecord.hpp, GlobeDelaunayTriangleRecord.hpp, GlobeHierarchyNodeRecord.hpp,
// GlobeCellVisualRecord.hpp, GlobeEdgeOverlayRecord.hpp, and ThermalGlobeUniforms.hpp.
struct GlobeVoronoiCellRecord {
    float4 directionAndAngularRadius;
    uint4 neighborCellsLow;
    uint4 neighborCellsHighAndCount;
    uint4 incidentEdgesLow;
    uint4 incidentEdgesHigh;
};

struct GlobeDelaunayTriangleRecord {
    uint4 vertexIndicesAndPadding;
    uint4 neighborTriangleIndicesAndPadding;
};

struct GlobeHierarchyNodeRecord {
    float4 centroidAndLeafFlag;
    uint4 childOrLeafIndices;
};

struct GlobeCellVisualRecord {
    // Natural mode: xyz = matte surface linear albedoRGB, w = surface temperatureKelvin.
    // Diagnostic mode: xyz = sRGB palette color, w = normalized scalar.
    float4 colorAndScalar;
    float4 tangentVectorAndStrength;
    // xyz = world-space tangent elevation gradient for strictly matte hillshading, w = surfaceElevationMeters.
    float4 surfaceElevationGradientAndMeters;
};

struct GlobeEdgeOverlayRecord {
    float4 colorAndWeight;
};

struct GlobeTileNodeRecord {
    uint4 childNodeIndices;
    uint4 sliceLevelBaseAndSpacing;
};

struct ThermalGlobeUniforms {
    float4x4 inverseViewProjection;
    float4 cameraPositionAndRadius;
    float4 temperatureEmissivityAndMapCenter;
    // x, y: flat map clip scale, z: flat map enabled (>0.5), w: solar daylight enabled (>0.5).
    float4 mapScaleAndVisibility;
    SpaceSkyLayout spaceSky;
    float4 flatMarkerLocationAndHeading;
    float4 globeMarkerNormalAndDepth;
    float4 globeMarkerHeadingAndProjectionScale;
    float4 projectedNorthAxis;
    float4 projectedSouthAxis;
    float4 regionalMapOptionsAndMetersPerOrbitalUnit;
    // x = surfacePressureScale (0.0 for airless planets), y = densityScaleHeightMeters, z = planetRadiusMeters, w = cameraExposureScale.
    float4 atmosphericShellParameters;
    uint4 regionalGridCountsAndFlags;
    uint4 rootHierarchyNodeIndices[5];
    // x: linear HDR radiance output (>0), y: scalar Elevation diagnostic layer (>0),
    // z: globe tile atlas ready (>0), w: topographic contours enabled (>0).
    uint4 outputModeAndPadding;
    AtmosphericOpticalUniforms atmosphericOptics;
    float4 cameraRightAndAspect;
    float4 cameraUpAndTangentHalfFieldOfView;
    float4 cameraForwardAndAltitudeUnits;
    // x: seaLevelReferenceMeters, y: elevationNegativeBoundMeters, z: elevationPositiveBoundMeters, w: reserved.
    float4 tileAtlasDatumAndElevationBounds;
    // x: active DisplayOutputMode (0 = SDR, 1 = Apple EDR linear, 2 = HDR10 ST.2084 Rec.2020 PQ),
    // y: paperWhiteLuminanceNits ([80, 500]), z: reserved, w: reserved.
    float4 displayOutputModeAndPaperWhiteNits;
};

struct ThermalGlobeVertexOutput {
    float4 clipPosition : SV_Position;
    float3 worldRay : TEXCOORD0;
    float2 clipCoordinates : TEXCOORD1;
    nointerpolation float3 previewEmissionRadiance : TEXCOORD2;
};
