#pragma once

// The edge geometry buffer mirrors GpuPlanetEdgeGeometry.hpp.
struct PlanetEdgeGeometry {
    uint firstCellIndex;
    uint secondCellIndex;
    float edgeLengthMeters;
    float centerDistanceMeters;
    float4 outwardFirst;
    float4 outwardSecond;
};
