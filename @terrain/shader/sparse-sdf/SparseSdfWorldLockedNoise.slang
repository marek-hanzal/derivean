// Exact 32-bit integer-modular world-locked lattice noise wrappers over SparseSdfGridUniforms (strictly <= 250 lines).
#pragma once

#include "sparse-sdf/WorldLockedLatticeNoise3D.slang"

// Exact 32-bit integer-modular world-locked lattice reduction with compile-time-friendly scaleTenths.
void computeExactWorldLockedLatticeCoordinatesFixedTenths(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                                          int scaleTenths, out int3 latticeCellOut,
                                                          out float3 latticeFractionOut) {
    const float exactScaleMeters = float(scaleTenths) * 0.1;
    const float3 chartDeltaWorld =
        chartPointMeters.x * grid.chartEastWorldAndRadius.xyz +
        chartPointMeters.y * grid.chartUpWorldAndBandACutout.xyz +
        chartPointMeters.z * grid.chartSouthWorldAndBandAOuter.xyz;
    const float3 chartWholeFloat = floor(chartDeltaWorld);
    const int3 wholeMeters = grid.anchorWorldWholeMetersAndSeedLow.xyz + int3(chartWholeFloat);
    const float3 fractionMeters = grid.anchorWorldFractionAndSeedHigh.xyz + (chartDeltaWorld - chartWholeFloat);

    const int3 wholeTenths = wholeMeters * 10;
    int3 baseQuotient = wholeTenths / scaleTenths;
    int3 remainderTenths = wholeTenths - baseQuotient * scaleTenths;
    const int3 negativeMask = int3(remainderTenths.x < 0 ? 1 : 0, remainderTenths.y < 0 ? 1 : 0,
                                   remainderTenths.z < 0 ? 1 : 0);
    baseQuotient -= negativeMask;
    remainderTenths += negativeMask * scaleTenths;

    const float3 remainderMeters = float3(remainderTenths) * 0.1 + fractionMeters;
    const float3 normalizedPosition = remainderMeters / exactScaleMeters;
    const float3 cellAdjustment = floor(normalizedPosition);
    latticeCellOut = baseQuotient + int3(cellAdjustment);
    latticeFractionOut = saturate(normalizedPosition - cellAdjustment);
}

void computeExactWorldLockedLatticeCoordinates(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                               float wavelengthMeters, out int3 latticeCellOut,
                                               out float3 latticeFractionOut) {
    const int scaleTenths = max(int(round(max(wavelengthMeters, 0.1) * 10.0)), 1);
    computeExactWorldLockedLatticeCoordinatesFixedTenths(grid, chartPointMeters, scaleTenths, latticeCellOut,
                                                         latticeFractionOut);
}

float evaluateExactWorldLockedNoiseSignedFixedTenths(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                                     int scaleTenths, uint seedSalt) {
    int3 baseCell;
    float3 fraction;
    computeExactWorldLockedLatticeCoordinatesFixedTenths(grid, chartPointMeters, scaleTenths, baseCell, fraction);
    const uint combinedSeed = seedSalt ^ uint(grid.anchorWorldWholeMetersAndSeedLow.w) ^
                              asuint(grid.anchorWorldFractionAndSeedHigh.w);
    const float3 quinticWeights = fraction * fraction * fraction * (fraction * (fraction * 6.0 - 15.0) + 10.0);
    return evaluateFactoredLatticeNoiseSigned(baseCell, quinticWeights, combinedSeed);
}

float evaluateExactWorldLockedNoiseSigned(SparseSdfGridUniforms grid, float3 chartPointMeters, float wavelengthMeters,
                                          uint seedSalt) {
    return evaluateExactWorldLockedNoiseSignedFixedTenths(
        grid, chartPointMeters, max(int(round(max(wavelengthMeters, 0.1) * 10.0)), 1), seedSalt);
}

float4 evaluateExactWorldLockedNoiseValueAndGradientChart(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                                          float wavelengthMeters, uint seedSalt) {
    const float exactScaleMeters = float(max(int(round(max(wavelengthMeters, 0.1) * 10.0)), 1)) * 0.1;
    int3 baseCell;
    float3 fraction;
    computeExactWorldLockedLatticeCoordinates(grid, chartPointMeters, exactScaleMeters, baseCell, fraction);
    const uint combinedSeed = seedSalt ^ uint(grid.anchorWorldWholeMetersAndSeedLow.w) ^
                              asuint(grid.anchorWorldFractionAndSeedHigh.w);
    const float3 quinticWeights = fraction * fraction * fraction * (fraction * (fraction * 6.0 - 15.0) + 10.0);
    const float3 oneMinusFraction = float3(1.0, 1.0, 1.0) - fraction;
    const float3 quinticDerivative = 30.0 * fraction * fraction * oneMinusFraction * oneMinusFraction;
    const float4 worldResult = evaluateFactoredLatticeNoiseValueAndGradientWorld(
        baseCell, quinticWeights, quinticDerivative, 1.0 / exactScaleMeters, combinedSeed);
    return float4(worldResult.x, projectWorldGradientToChartSpace(grid, worldResult.yzw));
}
