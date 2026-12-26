// Rebase-invariant 2D shifted patch noise, Deliot & Heitz (2019) simplex-triangle stochastic orientation lattice,
// and dyadic fixed-point plane projection shared across baked geological surface detail layers.
#pragma once

#include "planet-surface/SurfaceNoisePrimitives.slang"

float2 samplePatchHashPair(uint2 latticeCell) {
    const uint hashBits = surfaceGrainHashBits(uint3(latticeCell.x, latticeCell.y, 173u));
    return float2(float((hashBits >> 8u) & 4095u), float((hashBits >> 20u) & 4095u)) * (2.0 / 4095.0) - 1.0;
}

float2 evaluateShiftedPatchNoisePairTwoDimensional(uint2 biasedHorizontalCells, float2 horizontalFraction,
                                                   uint shiftBits, uint2 seedSalt, float2 latticeWarpOffset) {
    const float inverseCellWidth = 1.0 / float(1u << shiftBits);
    const float2 rawCoordinate =
        (float2(biasedHorizontalCells & ((1u << shiftBits) - 1u)) + horizontalFraction) * inverseCellWidth +
        latticeWarpOffset;
    const float2 cellCarry = floor(rawCoordinate);
    const float2 localFraction = rawCoordinate - cellCarry;
    const uint2 baseCell = (biasedHorizontalCells >> shiftBits) + asuint(int2(cellCarry)) + seedSalt;
    const float2 fade =
        localFraction * localFraction * localFraction * (localFraction * (6.0 * localFraction - 15.0) + 10.0);
    const float2 bottomRow = lerp(samplePatchHashPair(baseCell), samplePatchHashPair(baseCell + uint2(1u, 0u)), fade.x);
    const float2 topRow =
        lerp(samplePatchHashPair(baseCell + uint2(0u, 1u)), samplePatchHashPair(baseCell + uint2(1u, 1u)), fade.x);
    return lerp(bottomRow, topRow, fade.y);
}

float2 applyStochasticOrientation(float2 vectorValue, uint orientation, bool inverseTransform) {
    const float2 axisSigns = float2((orientation & 1u) != 0u ? -1.0 : 1.0, (orientation & 2u) != 0u ? -1.0 : 1.0);
    if (inverseTransform) {
        const float2 reflected = vectorValue * axisSigns;
        return (orientation & 4u) != 0u ? reflected.yx : reflected;
    }
    return ((orientation & 4u) != 0u ? vectorValue.yx : vectorValue) * axisSigns;
}

uint hashStochasticLatticeVertex(uint2 latticeVertex, uint axisSalt, uint orientationMask,
                                 out float2 coordinateOffsetOut) {
    const uint hashBits = surfaceGrainHashBits(uint3(latticeVertex.x, latticeVertex.y, axisSalt));
    coordinateOffsetOut = float2(float((hashBits >> 8u) & 4095u), float((hashBits >> 20u) & 4095u)) * (1.0 / 4096.0);
    return (hashBits >> 5u) & orientationMask;
}

uint evaluateRebaseInvariantSimplexStochasticPair(uint2 planeCells, float2 planeLocalMeters, float cellsPerMeter,
                                                  uint axisSalt, uint orientationMask, out float2 primaryOffsetOut,
                                                  out float2 secondaryOffsetOut, out float secondaryWeightOut) {
    const float simplexScale = 65536.0 / (cellsPerMeter * 5.6);
    const int2 rowHorizontalFixed = int2(round(float2(1.0, -0.57735027) * simplexScale));
    const int rowVerticalFixedY = int(round(1.15470054 * simplexScale));
    const uint phaseHorizontalBits =
        asuint(rowHorizontalFixed.x) * planeCells.x + asuint(rowHorizontalFixed.y) * planeCells.y;
    const uint phaseVerticalBits = asuint(rowVerticalFixedY) * planeCells.y;
    const float2 scaledLocal = planeLocalMeters * (cellsPerMeter / 65536.0);
    const float2 basePhase =
        float2(float(phaseHorizontalBits & 65535u), float(phaseVerticalBits & 65535u)) * (1.0 / 65536.0);
    const float2 shifted =
        basePhase + float2(dot(float2(rowHorizontalFixed), scaledLocal), float(rowVerticalFixedY) * scaledLocal.y);
    const float2 carry = floor(shifted);
    const float2 simplexLocal = shifted - carry;
    const uint2 baseVertex = (uint2(phaseHorizontalBits >> 16u, phaseVerticalBits >> 16u) + asuint(int2(carry))) & 65535u;
    const bool lowerTriangle = (simplexLocal.x + simplexLocal.y) <= 1.0;
    const uint2 vertexFirst = lowerTriangle ? baseVertex : ((baseVertex + uint2(1u, 1u)) & 65535u);
    const uint2 vertexSecond = (baseVertex + uint2(1u, 0u)) & 65535u;
    const uint2 vertexThird = (baseVertex + uint2(0u, 1u)) & 65535u;
    const float weightFirst = lowerTriangle ? (1.0 - simplexLocal.x - simplexLocal.y)
                                            : (simplexLocal.x + simplexLocal.y - 1.0);
    const float weightSecond = lowerTriangle ? simplexLocal.x : (1.0 - simplexLocal.y);
    const float weightThird = lowerTriangle ? simplexLocal.y : (1.0 - simplexLocal.x);
    uint2 primaryVertex = weightFirst >= weightSecond ? vertexFirst : vertexSecond;
    uint2 secondaryVertex = weightFirst >= weightSecond ? vertexSecond : vertexFirst;
    float primaryWeight = max(weightFirst, weightSecond);
    float secondaryWeight = min(weightFirst, weightSecond);
    float tertiaryWeight = weightThird;
    if (weightThird > primaryWeight) {
        tertiaryWeight = secondaryWeight;
        secondaryVertex = primaryVertex;
        secondaryWeight = primaryWeight;
        primaryVertex = vertexThird;
        primaryWeight = weightThird;
    } else if (weightThird > secondaryWeight) {
        tertiaryWeight = secondaryWeight;
        secondaryVertex = vertexThird;
        secondaryWeight = weightThird;
    }
    const float primaryMargin = max(primaryWeight - tertiaryWeight, 0.0);
    const float secondaryMargin = max(secondaryWeight - tertiaryWeight, 0.0);
    const float primaryPower = (primaryMargin * primaryMargin) * (primaryMargin * primaryMargin);
    const float secondaryPower = (secondaryMargin * secondaryMargin) * (secondaryMargin * secondaryMargin);
    secondaryWeightOut = secondaryPower / max(primaryPower + secondaryPower, 1.0e-8);
    const uint primaryOrientation =
        hashStochasticLatticeVertex(primaryVertex, axisSalt, orientationMask, primaryOffsetOut);
    secondaryOffsetOut = float2(0.0, 0.0);
    const uint secondaryOrientation = secondaryWeightOut > 0.06
        ? hashStochasticLatticeVertex(secondaryVertex, axisSalt, orientationMask, secondaryOffsetOut)
        : 0u;
    return primaryOrientation | (secondaryOrientation << 3u);
}

void projectRebaseInvariantPlaneCoordinate(
    uint2 planeCells, float2 planeLocalMeters, float2 planeDerivativeX, float2 planeDerivativeY, float cellsPerMeter,
    float inverseWavelengthMeters, float rotationCosine, float rotationSine, float2 warpOffsetMeters,
    out float2 tileCoordinateOut, out float2 tileDerivativeXOut, out float2 tileDerivativeYOut,
    out float2 rowHorizontalOut, out float2 rowVerticalOut
) {
    const float scaledInverseWavelength = inverseWavelengthMeters * (65536.0 / cellsPerMeter);
    const int2 rowHorizontalFixed = int2(round(float2(rotationCosine, -rotationSine) * scaledInverseWavelength));
    const int2 rowVerticalFixed = int2(round(float2(rotationSine, rotationCosine) * scaledInverseWavelength));
    const uint phaseHorizontalBits =
        asuint(rowHorizontalFixed.x) * planeCells.x + asuint(rowHorizontalFixed.y) * planeCells.y;
    const uint phaseVerticalBits =
        asuint(rowVerticalFixed.x) * planeCells.x + asuint(rowVerticalFixed.y) * planeCells.y;
    rowHorizontalOut = float2(rowHorizontalFixed) * (cellsPerMeter / 65536.0);
    rowVerticalOut = float2(rowVerticalFixed) * (cellsPerMeter / 65536.0);
    const float2 localMeters = planeLocalMeters + warpOffsetMeters;
    const float2 integerPhase =
        float2(float(phaseHorizontalBits & 65535u), float(phaseVerticalBits & 65535u)) * (1.0 / 65536.0);
    tileCoordinateOut =
        frac(integerPhase + float2(dot(rowHorizontalOut, localMeters), dot(rowVerticalOut, localMeters)));
    tileDerivativeXOut = float2(dot(rowHorizontalOut, planeDerivativeX), dot(rowVerticalOut, planeDerivativeX));
    tileDerivativeYOut = float2(dot(rowHorizontalOut, planeDerivativeY), dot(rowVerticalOut, planeDerivativeY));
}
