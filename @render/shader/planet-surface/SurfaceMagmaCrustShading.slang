// World-space anchor delta helper shared by opaque fluid molten crust shading.
#pragma once

#include "planet-surface/SurfaceMagmaCrustField.slang"
#include "planet-surface/SurfaceMagmaMoltenConvection.slang"

float3 evaluateMagmaSurfaceChartDeltaWorld(MagmaCrustShaderUniforms magmaUniforms, float2 chartPositionMeters,
                                           float3 chartEastWorld, float3 chartUpWorld, float3 chartSouthWorld) {
    const float planetRadiusMeters = max(magmaUniforms.anchorSurfaceChartAndRadius.w, 10000.0);
    const float2 scaledChart = chartPositionMeters / planetRadiusMeters;
    const float squaredOffset = dot(scaledChart, scaledChart);
    const float lengthFactor = sqrt(1.0 + squaredOffset);
    const float inverseLengthFactor = 1.0 / lengthFactor;
    const float3 fragmentSurfaceChart = float3(
        chartPositionMeters.x * inverseLengthFactor,
        -planetRadiusMeters * squaredOffset * inverseLengthFactor / (1.0 + lengthFactor),
        chartPositionMeters.y * inverseLengthFactor);
    const float3 deltaSurfaceChart = fragmentSurfaceChart - magmaUniforms.anchorSurfaceChartAndRadius.xyz;
    return deltaSurfaceChart.x * chartEastWorld + deltaSurfaceChart.y * chartUpWorld +
           deltaSurfaceChart.z * chartSouthWorld;
}
