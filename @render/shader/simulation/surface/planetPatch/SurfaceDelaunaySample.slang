#pragma once

struct SurfaceDelaunaySample {
    float bedrockElevationMeters;
    float thermalColumnDepthMeters;
    float baseTheta;
    float residualTheta;
    float chemicalCrustMeters;
    uint selectedMaterialIndex;
    bool differentiationActive;
    uint matchedTriangleIndex;
    float3 barycentricWeights;
    float3 queryDirectionInAnchor;
};
