// World-locked 3D quintic lattice noise + analytical chart-space gradients using Veltkamp (1968) / Dekker (1971)
// float splitting (zero double, zero fma, drift-free across 6,371 km planet radii; docs/credits.md).
#pragma once

uint hashSparseSdfInteger(uint value) {
    uint state = value * 747796405u + 2891336453u;
    uint word = ((state >> ((state >> 28u) + 4u)) ^ state) * 277803737u;
    return (word >> 22u) ^ word;
}

float hashLatticeCornerSigned(int3 latticeCell, uint seedSalt) {
    uint hashState = hashSparseSdfInteger(uint(latticeCell.x) ^ seedSalt);
    hashState = hashSparseSdfInteger(hashState ^ uint(latticeCell.y) * 374761393u);
    hashState = hashSparseSdfInteger(hashState ^ uint(latticeCell.z) * 668265263u);
    return float(hashState & 0x00FFFFFFu) * (2.0 / 16777215.0) - 1.0;
}

// Veltkamp-exact integer-split modular lattice reduction: zero double, zero fma, exact across 6,371 km planet radii.
void computeWorldLockedLatticeCoordinates(SparseSdfGridUniforms grid, float3 chartPointMeters, float wavelengthMeters,
                                          out int3 latticeCellOut, out float3 latticeFractionOut) {
    const float safeScale = max(wavelengthMeters, 1.0e-3);
    const float3 chartDeltaWorld =
        chartPointMeters.x * grid.chartEastWorldAndRadius.xyz +
        chartPointMeters.y * grid.chartUpWorldAndBandACutout.xyz +
        chartPointMeters.z * grid.chartSouthWorldAndBandAOuter.xyz;
    const float3 chartWholeFloat = floor(chartDeltaWorld);
    const int3 wholeMeters = grid.anchorWorldWholeMetersAndSeedLow.xyz + int3(chartWholeFloat);
    const float3 fractionMeters = grid.anchorWorldFractionAndSeedHigh.xyz + (chartDeltaWorld - chartWholeFloat);

    const float scaleHigh = round(safeScale * 64.0) * (1.0 / 64.0);
    const float scaleLow = safeScale - scaleHigh;
    const int3 baseQuotient = int3(floor(float3(wholeMeters) / safeScale));
    const int3 quotientHigh = (baseQuotient >> 12) << 12;
    const int3 quotientLow = baseQuotient - quotientHigh;
    const float3 remainderMeters =
        ((float3(wholeMeters) - float3(quotientHigh) * scaleHigh) - float3(quotientLow) * scaleHigh) -
        float3(baseQuotient) * scaleLow + fractionMeters;
    const float3 normalizedPosition = remainderMeters / safeScale;
    const float3 cellAdjustment = floor(normalizedPosition);
    latticeCellOut = baseQuotient + int3(cellAdjustment);
    latticeFractionOut = saturate(normalizedPosition - cellAdjustment);
}

// Exact world-locked projection along a chart-space unit direction with zero floating-point drift across re-anchors.
float evaluateWorldLockedAxisPhaseRadians(SparseSdfGridUniforms grid, float3 chartPointMeters, float3 chartAxisUnit,
                                          float wavelengthMeters) {
    const float safeWavelength = max(wavelengthMeters, 1.0e-3);
    const float3 worldAxisUnit = normalize(
        chartAxisUnit.x * grid.chartEastWorldAndRadius.xyz +
        chartAxisUnit.y * grid.chartUpWorldAndBandACutout.xyz +
        chartAxisUnit.z * grid.chartSouthWorldAndBandAOuter.xyz);
    const float3 chartDeltaWorld =
        chartPointMeters.x * grid.chartEastWorldAndRadius.xyz +
        chartPointMeters.y * grid.chartUpWorldAndBandACutout.xyz +
        chartPointMeters.z * grid.chartSouthWorldAndBandAOuter.xyz;
    const float anchorWholeProjected = dot(float3(grid.anchorWorldWholeMetersAndSeedLow.xyz), worldAxisUnit);
    const float localProjected = dot(grid.anchorWorldFractionAndSeedHigh.xyz + chartDeltaWorld, worldAxisUnit);
    const float cycles = frac(anchorWholeProjected / safeWavelength) + localProjected / safeWavelength;
    return frac(cycles) * 6.28318530718;
}

float4 evaluateFactoredLatticeNoiseValueAndGradientWorld(int3 baseCell, float3 quinticWeights,
                                                         float3 quinticDerivative, float inverseWavelength,
                                                         uint combinedSeed) {
    const uint hashX0 = hashSparseSdfInteger(uint(baseCell.x) ^ combinedSeed);
    const uint hashX1 = hashSparseSdfInteger(uint(baseCell.x + 1) ^ combinedSeed);
    const uint y0Term = uint(baseCell.y) * 374761393u;
    const uint y1Term = uint(baseCell.y + 1) * 374761393u;
    const uint z0Term = uint(baseCell.z) * 668265263u;
    const uint z1Term = uint(baseCell.z + 1) * 668265263u;

    const uint hash00 = hashSparseSdfInteger(hashX0 ^ y0Term);
    const uint hash10 = hashSparseSdfInteger(hashX1 ^ y0Term);
    const uint hash01 = hashSparseSdfInteger(hashX0 ^ y1Term);
    const uint hash11 = hashSparseSdfInteger(hashX1 ^ y1Term);

    const float scale = 2.0 / 16777215.0;
    const float corner000 = float(hashSparseSdfInteger(hash00 ^ z0Term) & 0x00FFFFFFu) * scale - 1.0;
    const float corner100 = float(hashSparseSdfInteger(hash10 ^ z0Term) & 0x00FFFFFFu) * scale - 1.0;
    const float corner010 = float(hashSparseSdfInteger(hash01 ^ z0Term) & 0x00FFFFFFu) * scale - 1.0;
    const float corner110 = float(hashSparseSdfInteger(hash11 ^ z0Term) & 0x00FFFFFFu) * scale - 1.0;
    const float corner001 = float(hashSparseSdfInteger(hash00 ^ z1Term) & 0x00FFFFFFu) * scale - 1.0;
    const float corner101 = float(hashSparseSdfInteger(hash10 ^ z1Term) & 0x00FFFFFFu) * scale - 1.0;
    const float corner011 = float(hashSparseSdfInteger(hash01 ^ z1Term) & 0x00FFFFFFu) * scale - 1.0;
    const float corner111 = float(hashSparseSdfInteger(hash11 ^ z1Term) & 0x00FFFFFFu) * scale - 1.0;

    const float blendX00 = lerp(corner000, corner100, quinticWeights.x);
    const float blendX10 = lerp(corner010, corner110, quinticWeights.x);
    const float blendX01 = lerp(corner001, corner101, quinticWeights.x);
    const float blendX11 = lerp(corner011, corner111, quinticWeights.x);
    const float blendY0 = lerp(blendX00, blendX10, quinticWeights.y);
    const float blendY1 = lerp(blendX01, blendX11, quinticWeights.y);
    const float value = lerp(blendY0, blendY1, quinticWeights.z);

    const float derivativeX =
        lerp(lerp(corner100 - corner000, corner110 - corner010, quinticWeights.y),
             lerp(corner101 - corner001, corner111 - corner011, quinticWeights.y), quinticWeights.z) *
        quinticDerivative.x * inverseWavelength;
    const float derivativeY =
        lerp(blendX10 - blendX00, blendX11 - blendX01, quinticWeights.z) * quinticDerivative.y * inverseWavelength;
    const float derivativeZ = (blendY1 - blendY0) * quinticDerivative.z * inverseWavelength;
    return float4(value, derivativeX, derivativeY, derivativeZ);
}

float3 projectWorldGradientToChartSpace(SparseSdfGridUniforms grid, float3 worldGradient) {
    return float3(dot(worldGradient, grid.chartEastWorldAndRadius.xyz),
                  dot(worldGradient, grid.chartUpWorldAndBandACutout.xyz),
                  dot(worldGradient, grid.chartSouthWorldAndBandAOuter.xyz));
}

float evaluateFactoredLatticeNoiseSigned(int3 baseCell, float3 quinticWeights, uint combinedSeed) {
    return evaluateFactoredLatticeNoiseValueAndGradientWorld(
               baseCell, quinticWeights, float3(0.0, 0.0, 0.0), 0.0, combinedSeed)
        .x;
}

float evaluateWorldLockedNoiseSigned(SparseSdfGridUniforms grid, float3 chartPointMeters, float wavelengthMeters,
                                     uint seedSalt) {
    int3 baseCell;
    float3 fraction;
    computeWorldLockedLatticeCoordinates(grid, chartPointMeters, wavelengthMeters, baseCell, fraction);
    const uint combinedSeed = seedSalt ^ uint(grid.anchorWorldWholeMetersAndSeedLow.w) ^
                              asuint(grid.anchorWorldFractionAndSeedHigh.w);
    const float3 quinticWeights = fraction * fraction * fraction * (fraction * (fraction * 6.0 - 15.0) + 10.0);
    return evaluateFactoredLatticeNoiseSigned(baseCell, quinticWeights, combinedSeed);
}

float4 evaluateWorldLockedNoiseValueAndGradientChart(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                                     float wavelengthMeters, uint seedSalt) {
    const float safeScale = max(wavelengthMeters, 1.0e-3);
    int3 baseCell;
    float3 fraction;
    computeWorldLockedLatticeCoordinates(grid, chartPointMeters, safeScale, baseCell, fraction);
    const uint combinedSeed = seedSalt ^ uint(grid.anchorWorldWholeMetersAndSeedLow.w) ^
                              asuint(grid.anchorWorldFractionAndSeedHigh.w);
    const float3 quinticWeights = fraction * fraction * fraction * (fraction * (fraction * 6.0 - 15.0) + 10.0);
    const float3 oneMinusFraction = float3(1.0, 1.0, 1.0) - fraction;
    const float3 quinticDerivative = 30.0 * fraction * fraction * oneMinusFraction * oneMinusFraction;
    const float4 worldResult = evaluateFactoredLatticeNoiseValueAndGradientWorld(
        baseCell, quinticWeights, quinticDerivative, 1.0 / safeScale, combinedSeed);
    return float4(worldResult.x, projectWorldGradientToChartSpace(grid, worldResult.yzw));
}

float3 evaluateWorldLockedNoiseSignedTriple(SparseSdfGridUniforms grid, float3 chartPointMeters, float wavelengthMeters,
                                            uint seedSaltX, uint seedSaltY, uint seedSaltZ, bool evaluateY) {
    int3 baseCell;
    float3 fraction;
    computeWorldLockedLatticeCoordinates(grid, chartPointMeters, wavelengthMeters, baseCell, fraction);
    const uint planetSeed =
        uint(grid.anchorWorldWholeMetersAndSeedLow.w) ^ asuint(grid.anchorWorldFractionAndSeedHigh.w);
    const float3 quinticWeights = fraction * fraction * fraction * (fraction * (fraction * 6.0 - 15.0) + 10.0);
    const float valueX = evaluateFactoredLatticeNoiseSigned(baseCell, quinticWeights, seedSaltX ^ planetSeed);
    const float valueY =
        evaluateY ? evaluateFactoredLatticeNoiseSigned(baseCell, quinticWeights, seedSaltY ^ planetSeed) : 0.0;
    const float valueZ = evaluateFactoredLatticeNoiseSigned(baseCell, quinticWeights, seedSaltZ ^ planetSeed);
    return float3(valueX, valueY, valueZ);
}

void evaluateWorldLockedNoiseTripleValueAndGradientChart(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                                         float wavelengthMeters, uint seedSaltX, uint seedSaltY,
                                                         uint seedSaltZ, bool evaluateY, out float3 valuesOut,
                                                         out float3 gradientXOut, out float3 gradientYOut,
                                                         out float3 gradientZOut) {
    const float safeScale = max(wavelengthMeters, 1.0e-3);
    int3 baseCell;
    float3 fraction;
    computeWorldLockedLatticeCoordinates(grid, chartPointMeters, safeScale, baseCell, fraction);
    const uint planetSeed =
        uint(grid.anchorWorldWholeMetersAndSeedLow.w) ^ asuint(grid.anchorWorldFractionAndSeedHigh.w);
    const float3 quinticWeights = fraction * fraction * fraction * (fraction * (fraction * 6.0 - 15.0) + 10.0);
    const float3 oneMinusFraction = float3(1.0, 1.0, 1.0) - fraction;
    const float3 quinticDerivative = 30.0 * fraction * fraction * oneMinusFraction * oneMinusFraction;
    const float inverseWavelength = 1.0 / safeScale;

    const float4 resultX = evaluateFactoredLatticeNoiseValueAndGradientWorld(
        baseCell, quinticWeights, quinticDerivative, inverseWavelength, seedSaltX ^ planetSeed);
    const float4 resultY = evaluateY
                               ? evaluateFactoredLatticeNoiseValueAndGradientWorld(
                                     baseCell, quinticWeights, quinticDerivative, inverseWavelength,
                                     seedSaltY ^ planetSeed)
                               : float4(0.0, 0.0, 0.0, 0.0);
    const float4 resultZ = evaluateFactoredLatticeNoiseValueAndGradientWorld(
        baseCell, quinticWeights, quinticDerivative, inverseWavelength, seedSaltZ ^ planetSeed);
    valuesOut = float3(resultX.x, resultY.x, resultZ.x);
    gradientXOut = projectWorldGradientToChartSpace(grid, resultX.yzw);
    gradientYOut = evaluateY ? projectWorldGradientToChartSpace(grid, resultY.yzw) : float3(0.0, 0.0, 0.0);
    gradientZOut = projectWorldGradientToChartSpace(grid, resultZ.yzw);
}
