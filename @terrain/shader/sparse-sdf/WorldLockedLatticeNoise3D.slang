// Cohesive world-locked 3D quintic lattice noise, exact integer-split axis projections, anisotropic lattice reduction,
// and analytical chart-space gradients using Veltkamp (1968) / Dekker (1971) splitting (286 lines; zero double/fma).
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

// Exact integer+residual projection dot(anchorWhole + anchorFraction + localWorldOffset, worldAxisUnit) split into
// exact integer meters + sub-millimeter float remainder (zero double, zero fma, immune to FP32 catastrophic
// cancellation and fast-math reassociation across 6,371 km planet radii).
void computeExactWorldLockedAxisProjectionMeters(SparseSdfGridUniforms grid, float3 localWorldOffsetMeters,
                                                 float3 worldAxisUnit, out int wholeMetersOut,
                                                 out float fractionMetersOut) {
    const int3 anchorWhole = grid.anchorWorldWholeMetersAndSeedLow.xyz;
    const int3 anchorBlocks = anchorWhole / 4096;
    const int3 anchorLow = anchorWhole - anchorBlocks * 4096;

    const int3 axisHighInt = int3(round(worldAxisUnit * 2048.0));
    const float3 axisLow = worldAxisUnit - float3(axisHighInt) * (1.0 / 2048.0);
    const int3 axisMidInt = int3(round(axisLow * 4194304.0));
    const float3 axisTail = axisLow - float3(axisMidInt) * (1.0 / 4194304.0);

    const int highWholeMeters =
        (anchorBlocks.x * axisHighInt.x + anchorBlocks.y * axisHighInt.y + anchorBlocks.z * axisHighInt.z) * 2;
    const int lowHighTicks2048 =
        anchorLow.x * axisHighInt.x + anchorLow.y * axisHighInt.y + anchorLow.z * axisHighInt.z;
    const int lowHighWhole = lowHighTicks2048 / 2048;
    const int lowHighRemainder = lowHighTicks2048 - lowHighWhole * 2048;
    const int highMidTicks1024 =
        anchorBlocks.x * axisMidInt.x + anchorBlocks.y * axisMidInt.y + anchorBlocks.z * axisMidInt.z;
    const int highMidWhole = highMidTicks1024 / 1024;
    const int highMidRemainder = highMidTicks1024 - highMidWhole * 1024;

    const float residualMeters =
        float(lowHighRemainder) * (1.0 / 2048.0) + float(highMidRemainder) * (1.0 / 1024.0) +
        dot(float3(anchorBlocks) * 4096.0, axisTail) + dot(float3(anchorLow), axisLow) +
        dot(grid.anchorWorldFractionAndSeedHigh.xyz + localWorldOffsetMeters, worldAxisUnit);
    const float residualWholeFloat = floor(residualMeters);
    wholeMetersOut = highWholeMeters + lowHighWhole + highMidWhole + int(residualWholeFloat);
    fractionMetersOut = residualMeters - residualWholeFloat;
}

// Veltkamp-exact integer cell index and [0, 1) fraction along any unit world axis (zero re-anchor drift).
void computeExactWorldLockedAxisCellAndFraction(SparseSdfGridUniforms grid, float3 localWorldOffsetMeters,
                                                float3 worldAxisUnit, float spacingMeters, out int cellIndexOut,
                                                out float cellFractionOut) {
    const float safeSpacing = max(spacingMeters, 1.0e-3);
    int wholeMeters;
    float fractionMeters;
    computeExactWorldLockedAxisProjectionMeters(grid, localWorldOffsetMeters, worldAxisUnit, wholeMeters,
                                                fractionMeters);
    const float scaleHigh = round(safeSpacing * 64.0) * (1.0 / 64.0);
    const float scaleLow = safeSpacing - scaleHigh;
    const int baseQuotient = int(floor(float(wholeMeters) / safeSpacing));
    const int quotientHigh = (baseQuotient / 4096) * 4096;
    const int quotientLow = baseQuotient - quotientHigh;
    const float remainderMeters =
        ((float(wholeMeters) - float(quotientHigh) * scaleHigh) - float(quotientLow) * scaleHigh) -
        float(baseQuotient) * scaleLow + fractionMeters;
    const float normalizedPosition = remainderMeters / safeSpacing;
    const float cellAdjustment = floor(normalizedPosition);
    cellIndexOut = baseQuotient + int(cellAdjustment);
    cellFractionOut = saturate(normalizedPosition - cellAdjustment);
}

// Veltkamp-exact anisotropic 3D world-locked lattice coordinates with constant per-ECEF-axis wavelengths.
void computeWorldLockedAnisotropicLatticeCoordinates(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                                     float3 worldAxisWavelengthsMeters, out int3 latticeCellOut,
                                                     out float3 latticeFractionOut) {
    const float3 safeScale = max(worldAxisWavelengthsMeters, float3(1.0e-3, 1.0e-3, 1.0e-3));
    const float3 chartDeltaWorld =
        chartPointMeters.x * grid.chartEastWorldAndRadius.xyz +
        chartPointMeters.y * grid.chartUpWorldAndBandACutout.xyz +
        chartPointMeters.z * grid.chartSouthWorldAndBandAOuter.xyz;
    const float3 chartWholeFloat = floor(chartDeltaWorld);
    const int3 wholeMeters = grid.anchorWorldWholeMetersAndSeedLow.xyz + int3(chartWholeFloat);
    const float3 fractionMeters = grid.anchorWorldFractionAndSeedHigh.xyz + (chartDeltaWorld - chartWholeFloat);

    const float3 scaleHigh = round(safeScale * 64.0) * (1.0 / 64.0);
    const float3 scaleLow = safeScale - scaleHigh;
    const int3 baseQuotient = int3(floor(float3(wholeMeters) / safeScale));
    const int3 quotientHigh = (baseQuotient / 4096) * 4096;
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
    int unusedCellIndex;
    float cellFraction;
    computeExactWorldLockedAxisCellAndFraction(grid, chartDeltaWorld, worldAxisUnit, safeWavelength, unusedCellIndex,
                                               cellFraction);
    return cellFraction * 6.28318530718;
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

float evaluateWorldLockedAnisotropicNoiseSigned(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                                float3 worldAxisWavelengthsMeters, uint seedSalt) {
    int3 baseCell;
    float3 fraction;
    computeWorldLockedAnisotropicLatticeCoordinates(grid, chartPointMeters, worldAxisWavelengthsMeters, baseCell,
                                                    fraction);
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
