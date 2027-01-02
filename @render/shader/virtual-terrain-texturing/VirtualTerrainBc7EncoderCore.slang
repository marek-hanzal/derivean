// Fast single-pass GPU BC7 Mode 6 + Mode 5 (4-rotation) block encoder with covariance principal-axis initialization,
// closed-form linear least-squares endpoint refinement, optimal parity-bit selection, and exact hardware-decode SSE
// mode selection. References: Khronos Data Format Specification v1.3 (BPTC / BC7); van Waveren & Castano (2007-2020);
// Intel ISPC Texture Compressor / Microsoft DirectXTex GPU BC7 encoder (docs/credits.md). Strictly <= 250 lines.
#pragma once

#include "virtual-terrain-texturing/VirtualTerrainBc7Bitstream.slang"
#include "virtual-terrain-texturing/VirtualTerrainBc7ModeFive.slang"

float4 computeFourChannelPrincipalAxis(float4 blockTexels[16], float4 meanColor, float4 boundingDiagonal) {
    float covarianceRedRed = 0.0;
    float covarianceRedGreen = 0.0;
    float covarianceRedBlue = 0.0;
    float covarianceRedAlpha = 0.0;
    float covarianceGreenGreen = 0.0;
    float covarianceGreenBlue = 0.0;
    float covarianceGreenAlpha = 0.0;
    float covarianceBlueBlue = 0.0;
    float covarianceBlueAlpha = 0.0;
    float covarianceAlphaAlpha = 0.0;

    [unroll]
    for (uint texelIndex = 0u; texelIndex < 16u; ++texelIndex) {
        const float4 centered = blockTexels[texelIndex] - meanColor;
        covarianceRedRed += centered.x * centered.x;
        covarianceRedGreen += centered.x * centered.y;
        covarianceRedBlue += centered.x * centered.z;
        covarianceRedAlpha += centered.x * centered.w;
        covarianceGreenGreen += centered.y * centered.y;
        covarianceGreenBlue += centered.y * centered.z;
        covarianceGreenAlpha += centered.y * centered.w;
        covarianceBlueBlue += centered.z * centered.z;
        covarianceBlueAlpha += centered.z * centered.w;
        covarianceAlphaAlpha += centered.w * centered.w;
    }

    float4 axis = dot(boundingDiagonal, boundingDiagonal) > 1.0e-4 ? boundingDiagonal : float4(1.0, 1.0, 1.0, 1.0);
    [unroll]
    for (uint iteration = 0u; iteration < 3u; ++iteration) {
        const float4 nextAxis = float4(
            covarianceRedRed * axis.x + covarianceRedGreen * axis.y + covarianceRedBlue * axis.z +
                covarianceRedAlpha * axis.w,
            covarianceRedGreen * axis.x + covarianceGreenGreen * axis.y + covarianceGreenBlue * axis.z +
                covarianceGreenAlpha * axis.w,
            covarianceRedBlue * axis.x + covarianceGreenBlue * axis.y + covarianceBlueBlue * axis.z +
                covarianceBlueAlpha * axis.w,
            covarianceRedAlpha * axis.x + covarianceGreenAlpha * axis.y + covarianceBlueAlpha * axis.z +
                covarianceAlphaAlpha * axis.w);
        const float axisLengthSquared = dot(nextAxis, nextAxis);
        if (axisLengthSquared <= 1.0e-6) {
            break;
        }
        axis = nextAxis * rsqrt(axisLengthSquared);
    }
    const float finalLengthSquared = dot(axis, axis);
    return finalLengthSquared > 1.0e-6 ? (axis * rsqrt(finalLengthSquared)) : float4(0.5, 0.5, 0.5, 0.5);
}

void refineModeSixEndpointsLeastSquares(float4 blockTexels[16], inout float4 endpointZero, inout float4 endpointOne) {
    [unroll]
    for (uint iteration = 0u; iteration < 2u; ++iteration) {
        const float4 spanVector = endpointOne - endpointZero;
        const float spanLengthSquared = dot(spanVector, spanVector);
        if (spanLengthSquared <= 1.0e-4) {
            break;
        }
        const float inverseSpanLengthSquared = rcp(spanLengthSquared);
        float matrixElementZeroZero = 0.0;
        float matrixElementZeroOne = 0.0;
        float matrixElementOneOne = 0.0;
        float4 rightHandSideZero = float4(0.0, 0.0, 0.0, 0.0);
        float4 rightHandSideOne = float4(0.0, 0.0, 0.0, 0.0);

        [unroll]
        for (uint texelIndex = 0u; texelIndex < 16u; ++texelIndex) {
            const float projection = saturate(dot(blockTexels[texelIndex] - endpointZero, spanVector) *
                                              inverseSpanLengthSquared);
            const uint quantizedIndex = uint(clamp(round(projection * 15.0), 0.0, 15.0));
            const float weightOne = virtualTerrainBc7FourBitWeightFractions[quantizedIndex];
            const float weightZero = 1.0 - weightOne;
            matrixElementZeroZero += weightZero * weightZero;
            matrixElementZeroOne += weightZero * weightOne;
            matrixElementOneOne += weightOne * weightOne;
            rightHandSideZero += weightZero * blockTexels[texelIndex];
            rightHandSideOne += weightOne * blockTexels[texelIndex];
        }

        const float determinant =
            matrixElementZeroZero * matrixElementOneOne - matrixElementZeroOne * matrixElementZeroOne;
        if (determinant > 1.0e-4) {
            const float inverseDeterminant = rcp(determinant);
            endpointZero = clamp((matrixElementOneOne * rightHandSideZero - matrixElementZeroOne * rightHandSideOne) *
                                     inverseDeterminant,
                                 0.0, 255.0);
            endpointOne = clamp((matrixElementZeroZero * rightHandSideOne - matrixElementZeroOne * rightHandSideZero) *
                                    inverseDeterminant,
                                0.0, 255.0);
        }
    }
}

uint4 evaluateBc7ModeSixCandidate(float4 blockTexels[16], float4 meanColor, float4 boundingDiagonal,
                                  out float bestSquaredErrorOut) {
    const float4 principalAxis = computeFourChannelPrincipalAxis(blockTexels, meanColor, boundingDiagonal);
    float minimumProjection = 1.0e9;
    float maximumProjection = -1.0e9;
    [unroll]
    for (uint texelIndex = 0u; texelIndex < 16u; ++texelIndex) {
        const float projection = dot(blockTexels[texelIndex] - meanColor, principalAxis);
        minimumProjection = min(minimumProjection, projection);
        maximumProjection = max(maximumProjection, projection);
    }

    float4 endpointZero = clamp(meanColor + principalAxis * minimumProjection, 0.0, 255.0);
    float4 endpointOne = clamp(meanColor + principalAxis * maximumProjection, 0.0, 255.0);
    refineModeSixEndpointsLeastSquares(blockTexels, endpointZero, endpointOne);

    bestSquaredErrorOut = 1.0e30;
    uint4 bestQuantizedZero = uint4(0u, 0u, 0u, 0u);
    uint4 bestQuantizedOne = uint4(0u, 0u, 0u, 0u);
    uint bestParityZero = 0u;
    uint bestParityOne = 0u;
    uint bestIndices[16];
    [unroll]
    for (uint texelIndex = 0u; texelIndex < 16u; ++texelIndex) {
        bestIndices[texelIndex] = 0u;
    }

    [unroll]
    for (uint parityCombination = 0u; parityCombination < 4u; ++parityCombination) {
        const uint candidateParityZero = parityCombination & 1u;
        const uint candidateParityOne = (parityCombination >> 1u) & 1u;
        const uint4 candidateQuantizedZero =
            uint4(clamp(round((endpointZero - float(candidateParityZero)) * 0.5), 0.0, 127.0));
        const uint4 candidateQuantizedOne =
            uint4(clamp(round((endpointOne - float(candidateParityOne)) * 0.5), 0.0, 127.0));
        const float4 decodedEndpointZero = float4((candidateQuantizedZero << 1u) | candidateParityZero);
        const float4 decodedEndpointOne = float4((candidateQuantizedOne << 1u) | candidateParityOne);
        const float4 spanVector = decodedEndpointOne - decodedEndpointZero;
        const float spanLengthSquared = dot(spanVector, spanVector);
        const float inverseSpanLengthSquared = spanLengthSquared > 1.0e-4 ? rcp(spanLengthSquared) : 0.0;

        float candidateSquaredError = 0.0;
        uint candidateIndices[16];
        [unroll]
        for (uint texelIndex = 0u; texelIndex < 16u; ++texelIndex) {
            const float projection = saturate(dot(blockTexels[texelIndex] - decodedEndpointZero, spanVector) *
                                              inverseSpanLengthSquared);
            const uint baseIndex = uint(clamp(round(projection * 15.0), 0.0, 15.0));
            const float4 decodedBase = interpolateBc7UnormEightChannelVector(
                decodedEndpointZero, decodedEndpointOne, virtualTerrainBc7FourBitWeights[baseIndex]);
            const float4 baseDifference = blockTexels[texelIndex] - decodedBase;
            float bestTexelError = dot(baseDifference, baseDifference);
            uint chosenIndex = baseIndex;

            if (baseIndex > 0u) {
                const float4 decodedLower = interpolateBc7UnormEightChannelVector(
                    decodedEndpointZero, decodedEndpointOne, virtualTerrainBc7FourBitWeights[baseIndex - 1u]);
                const float4 lowerDifference = blockTexels[texelIndex] - decodedLower;
                const float lowerError = dot(lowerDifference, lowerDifference);
                if (lowerError < bestTexelError) {
                    bestTexelError = lowerError;
                    chosenIndex = baseIndex - 1u;
                }
            }
            if (baseIndex < 15u) {
                const float4 decodedUpper = interpolateBc7UnormEightChannelVector(
                    decodedEndpointZero, decodedEndpointOne, virtualTerrainBc7FourBitWeights[baseIndex + 1u]);
                const float4 upperDifference = blockTexels[texelIndex] - decodedUpper;
                const float upperError = dot(upperDifference, upperDifference);
                if (upperError < bestTexelError) {
                    bestTexelError = upperError;
                    chosenIndex = baseIndex + 1u;
                }
            }
            candidateIndices[texelIndex] = chosenIndex;
            candidateSquaredError += bestTexelError;
        }

        if (candidateSquaredError < bestSquaredErrorOut) {
            bestSquaredErrorOut = candidateSquaredError;
            bestQuantizedZero = candidateQuantizedZero;
            bestQuantizedOne = candidateQuantizedOne;
            bestParityZero = candidateParityZero;
            bestParityOne = candidateParityOne;
            [unroll]
            for (uint texelIndex = 0u; texelIndex < 16u; ++texelIndex) {
                bestIndices[texelIndex] = candidateIndices[texelIndex];
            }
        }
    }

    return packBc7ModeSixBlock(bestQuantizedZero, bestQuantizedOne, bestParityZero, bestParityOne, bestIndices);
}

// Encodes one 4x4 RGBA8 block (values in [0..255]) into a 128-bit BC7 block choosing strictly the lower-error result
// between Mode 6 (4-bit RGBA ramp) and Mode 5 (2-bit color + independent 2-bit scalar across all 4 channel rotations).
uint4 encodeVirtualTerrainBlockBc7(float4 blockTexels[16]) {
    float4 minimumColor = float4(255.0, 255.0, 255.0, 255.0);
    float4 maximumColor = float4(0.0, 0.0, 0.0, 0.0);
    float4 colorSum = float4(0.0, 0.0, 0.0, 0.0);
    [unroll]
    for (uint texelIndex = 0u; texelIndex < 16u; ++texelIndex) {
        minimumColor = min(minimumColor, blockTexels[texelIndex]);
        maximumColor = max(maximumColor, blockTexels[texelIndex]);
        colorSum += blockTexels[texelIndex];
    }
    const float4 meanColor = colorSum * (1.0 / 16.0);
    const float4 boundingDiagonal = maximumColor - minimumColor;

    float bestSquaredError = 1.0e30;
    uint4 bestBlock = evaluateBc7ModeSixCandidate(blockTexels, meanColor, boundingDiagonal, bestSquaredError);
    // Early-exit when Mode 6 already exceeds ~54 dB PSNR (<= 0.5/255 RMSE across all 16 x 4 channel samples).
    if (bestSquaredError <= 16.0) {
        return bestBlock;
    }

    [unroll]
    for (uint rotationMode = 0u; rotationMode < 4u; ++rotationMode) {
        float modeFiveSquaredError = 1.0e30;
        const uint4 modeFiveBlock =
            evaluateBc7ModeFiveSingleRotation(blockTexels, rotationMode, modeFiveSquaredError);
        if (modeFiveSquaredError < bestSquaredError) {
            bestSquaredError = modeFiveSquaredError;
            bestBlock = modeFiveBlock;
        }
    }
    return bestBlock;
}
