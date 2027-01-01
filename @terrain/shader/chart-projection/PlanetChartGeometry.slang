// Cancellation-free planetary gnomonic chart projection shared bit-for-bit across @terrain GPU geometry builders
// (prismatic column meshlets) and @render visibility/shadow/meshlet passes (zero @render dependencies).
#pragma once

// Projects a chart point (east, south, elevation) in meters onto planet-anchor-projected space and returns outward unit.
float3 projectPlanetChartPointToAnchorMeters(float planetRadiusMeters, float2 chartMeters, float elevationMeters,
                                             out float3 outwardUnitOut) {
    const float safeRadiusMeters = max(planetRadiusMeters, 1.0);
    const float2 scaledChart = chartMeters / safeRadiusMeters;
    const float squaredOffset = dot(scaledChart, scaledChart);
    const float lengthFactor = sqrt(1.0 + squaredOffset);
    const float inverseLengthFactor = 1.0 / lengthFactor;
    const float radialDropFactor = squaredOffset * inverseLengthFactor / (1.0 + lengthFactor);
    outwardUnitOut = float3(scaledChart.x, 1.0, scaledChart.y) * inverseLengthFactor;
    return float3(
        (chartMeters.x + scaledChart.x * elevationMeters) * inverseLengthFactor,
        elevationMeters - (safeRadiusMeters + elevationMeters) * radialDropFactor,
        (chartMeters.y + scaledChart.y * elevationMeters) * inverseLengthFactor);
}
