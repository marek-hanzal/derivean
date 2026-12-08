#pragma once

// Corner vectors are ordered southwest, southeast, northeast, northwest.
struct SurfaceMeshColumnGeometry {
    float4 heights;
    float4 temperatures;
    float4 continuousHeights;
    float4 morphWeights;
    bool4 cliffs;
    float3 southWestNormal;
    float3 southEastNormal;
    float3 northEastNormal;
    float3 northWestNormal;
    float smoothFactor;
    bool touchesRigidBlocks;
};
