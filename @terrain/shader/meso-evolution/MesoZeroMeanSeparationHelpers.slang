// Pure zero-mean high-pass separation helpers for LiveMesoSurfaceTilePool finalization: 13-tap Gaussian macro blur
// weights (sigma = 2.05 cells ~ 193 m), C^2 uniform cubic B-spline macro-mean reconstruction (effective R_macro ~ 202 m),
// local readback-block interpolation, and C^2-continuous +-20 m physical soft clamp (exact identity inside +-14 m).
#pragma once

static const uint liveMesoCoarseMacroPackedSide = 64u;
static const uint liveMesoCoarseMacroGridDimension = 128u;
static const float liveMesoMacroGaussianWeights[7] = {
    0.1948718, 0.1730127, 0.1210779, 0.0667898, 0.0290412, 0.0099535, 0.0026890,
};

// C^2-continuous physical clamp: exact identity inside [-14 m, +14 m], asymptotically bounded inside (-20 m, +20 m).
float applyZeroMeanSoftClampMeters(float rawZeroMeanDeltaMeters) {
    const float linearThresholdMeters = 14.0;
    const float softHeadroomMeters = 6.0;
    const float magnitude = abs(rawZeroMeanDeltaMeters);
    if (magnitude <= linearThresholdMeters) {
        return rawZeroMeanDeltaMeters;
    }
    const float excessMeters = magnitude - linearThresholdMeters;
    const float normalizedExcess = min(excessMeters / softHeadroomMeters, 20.0);
    const float compressedMagnitude = linearThresholdMeters + softHeadroomMeters * tanh(normalizedExcess);
    return (rawZeroMeanDeltaMeters >= 0.0) ? compressedMagnitude : -compressedMagnitude;
}

float4 evaluateUniformCubicBSplineWeights(float fraction) {
    const float complement = 1.0 - fraction;
    const float squared = fraction * fraction;
    const float cubed = squared * fraction;
    return float4((complement * complement * complement) * (1.0 / 6.0),
                  (3.0 * cubed - 6.0 * squared + 4.0) * (1.0 / 6.0),
                  (-3.0 * cubed + 3.0 * squared + 3.0 * fraction + 1.0) * (1.0 / 6.0), cubed * (1.0 / 6.0));
}

float loadCoarseMacroMeanCellFromBuffer(RWStructuredBuffer<float4> packedMacroBuffer, int coarseEastIndex,
                                        int coarseSouthIndex) {
    const int maximumIndex = int(liveMesoCoarseMacroGridDimension - 1u);
    const uint clampedEast = uint(clamp(coarseEastIndex, 0, maximumIndex));
    const uint clampedSouth = uint(clamp(coarseSouthIndex, 0, maximumIndex));
    const float4 packedQuadrant =
        packedMacroBuffer[(clampedSouth >> 1u) * liveMesoCoarseMacroPackedSide + (clampedEast >> 1u)];
    const bool eastOdd = (clampedEast & 1u) != 0u;
    const bool southOdd = (clampedSouth & 1u) != 0u;
    return southOdd ? (eastOdd ? packedQuadrant.w : packedQuadrant.z)
                    : (eastOdd ? packedQuadrant.y : packedQuadrant.x);
}

float sampleCoarseMacroMeanCubicBSpline(RWStructuredBuffer<float4> packedMacroBuffer, float2 texelCoordinates,
                                        uint sourceDimension) {
    const float texelsPerCoarseCell = max(float(sourceDimension) / float(liveMesoCoarseMacroGridDimension), 1.0);
    const float centerOffset = 0.5 * (texelsPerCoarseCell - 1.0);
    const float2 continuousCoordinate = (texelCoordinates - float2(centerOffset, centerOffset)) / texelsPerCoarseCell;
    const int2 baseCoordinate = int2(floor(continuousCoordinate));
    const float2 fraction = continuousCoordinate - float2(baseCoordinate);
    const float4 weightsEast = evaluateUniformCubicBSplineWeights(fraction.x);
    const float4 weightsSouth = evaluateUniformCubicBSplineWeights(fraction.y);
    const float eastWeightList[4] = {weightsEast.x, weightsEast.y, weightsEast.z, weightsEast.w};
    const float southWeightList[4] = {weightsSouth.x, weightsSouth.y, weightsSouth.z, weightsSouth.w};
    float weightedMeanSum = 0.0;
    [unroll]
    for (int offsetSouth = -1; offsetSouth <= 2; ++offsetSouth) {
        float rowSum = 0.0;
        [unroll]
        for (int offsetEast = -1; offsetEast <= 2; ++offsetEast) {
            rowSum += loadCoarseMacroMeanCellFromBuffer(packedMacroBuffer, baseCoordinate.x + offsetEast,
                                                        baseCoordinate.y + offsetSouth) *
                      eastWeightList[offsetEast + 1];
        }
        weightedMeanSum += rowSum * southWeightList[offsetSouth + 1];
    }
    return weightedMeanSum;
}

float interpolateLocalBlockMacroMean(float4 blockQuadrantMeans, int2 localBlockOffset, uint blockSize) {
    const float halfCell = 0.25 * float(blockSize);
    const float stepSpan = max(0.5 * float(blockSize), 1.0);
    const float2 blendFraction =
        saturate((float2(localBlockOffset) - float2(halfCell - 0.5, halfCell - 0.5)) / stepSpan);
    const float northMean = lerp(blockQuadrantMeans.x, blockQuadrantMeans.y, blendFraction.x);
    const float southMean = lerp(blockQuadrantMeans.z, blockQuadrantMeans.w, blendFraction.x);
    return lerp(northMean, southMean, blendFraction.y);
}
