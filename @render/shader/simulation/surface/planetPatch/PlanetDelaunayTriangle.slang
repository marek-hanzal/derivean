#pragma once

struct PlanetDelaunayTriangle {
    float4 dualBasis0AndBedrock0;
    float4 dualBasis1AndBedrock1;
    float4 dualBasis2AndBedrock2;
    float4 fluidDepth012;
    float4 depthEnthalpyHigh012;
    float4 depthEnthalpyLow012;
    float4 chemicalCrustMetersAndDifferentiation;
    uint4 vertexMaterialIndices;
    float4 firstVertexColumnMomentumInAnchor;
    float4 secondVertexColumnMomentumInAnchor;
    float4 thirdVertexColumnMomentumInAnchor;
};
