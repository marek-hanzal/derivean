#pragma once

struct SurfaceHeightPatch {
    int2 minimumCell;
    float4 cornerHeightsMeters;
    float4 cornerRatesMetersPerSecond;
    bool interpolatesCellCenters;
};
