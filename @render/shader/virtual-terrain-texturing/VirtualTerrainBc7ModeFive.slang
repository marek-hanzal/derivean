// BC7 Mode 5 (1 subset, 2-bit component rotation, RGB 7.7.7 + independent A 8.8, dual 2-bit index streams) single-pass
// GPU candidate evaluator for uncorrelated alpha/roughness or orthogonal 2D micro-normal blocks.
// Reference: Khronos Data Format Specification v1.3, Section 18.2 (BPTC / BC7 Mode 5); Microsoft Direct3D 11 BC7
// Format Mode Reference (docs/credits.md). Strictly <= 250 lines.
#pragma once

#include "virtual-terrain-texturing/VirtualTerrainBc7Bitstream.slang"

void extractRotatedModeFiveChannels(float4 texel, uint rotationMode, out float3 colorChannelsOut,
                                    out float scalarChannelOut) {
    if (rotationMode == 1u) {
        colorChannelsOut = float3(texel.w, texel.y, texel.z);
        scalarChannelOut = texel.x;
    } else if (rotationMode == 2u) {
        colorChannelsOut = float3(texel.x, texel.w, texel.z);
        scalarChannelOut = texel.y;
    } else if (rotationMode == 3u) {
        colorChannelsOut = float3(texel.x, texel.y, texel.w);
        scalarChannelOut = texel.z;
    } else {
        colorChannelsOut = texel.xyz;
        scalarChannelOut = texel.w;
    }
}

uint4 evaluateBc7ModeFiveSingleRotation(float4 blockTexels[16], uint rotationMode, out float totalSquaredErrorOut) {
    float3 colorMinimum = float3(255.0, 255.0, 255.0);
    float3 colorMaximum = float3(0.0, 0.0, 0.0);
    float3 colorSum = float3(0.0, 0.0, 0.0);
    float scalarMinimum = 255.0;
    float scalarMaximum = 0.0;

    [unroll]
    for (uint texelIndex = 0u; texelIndex < 16u; ++texelIndex) {
        float3 colorValue;
        float scalarValue;
        extractRotatedModeFiveChannels(blockTexels[texelIndex], rotationMode, colorValue, scalarValue);
        colorMinimum = min(colorMinimum, colorValue);
        colorMaximum = max(colorMaximum, colorValue);
        colorSum += colorValue;
        scalarMinimum = min(scalarMinimum, scalarValue);
        scalarMaximum = max(scalarMaximum, scalarValue);
    }

    const float3 colorMean = colorSum * (1.0 / 16.0);
    float colorCovarianceRedRed = 0.0;
    float colorCovarianceRedGreen = 0.0;
    float colorCovarianceRedBlue = 0.0;
    float colorCovarianceGreenGreen = 0.0;
    float colorCovarianceGreenBlue = 0.0;
    float colorCovarianceBlueBlue = 0.0;
    [unroll]
    for (uint texelIndex = 0u; texelIndex < 16u; ++texelIndex) {
        float3 colorValue;
        float unusedScalar;
        extractRotatedModeFiveChannels(blockTexels[texelIndex], rotationMode, colorValue, unusedScalar);
        const float3 centered = colorValue - colorMean;
        colorCovarianceRedRed += centered.x * centered.x;
        colorCovarianceRedGreen += centered.x * centered.y;
        colorCovarianceRedBlue += centered.x * centered.z;
        colorCovarianceGreenGreen += centered.y * centered.y;
        colorCovarianceGreenBlue += centered.y * centered.z;
        colorCovarianceBlueBlue += centered.z * centered.z;
    }

    float3 colorAxis = colorMaximum - colorMinimum;
    if (dot(colorAxis, colorAxis) <= 1.0e-4) {
        colorAxis = float3(1.0, 1.0, 1.0);
    }
    [unroll]
    for (uint iteration = 0u; iteration < 2u; ++iteration) {
        const float3 nextAxis = float3(
            colorCovarianceRedRed * colorAxis.x + colorCovarianceRedGreen * colorAxis.y +
                colorCovarianceRedBlue * colorAxis.z,
            colorCovarianceRedGreen * colorAxis.x + colorCovarianceGreenGreen * colorAxis.y +
                colorCovarianceGreenBlue * colorAxis.z,
            colorCovarianceRedBlue * colorAxis.x + colorCovarianceGreenBlue * colorAxis.y +
                colorCovarianceBlueBlue * colorAxis.z);
        const float axisLengthSquared = dot(nextAxis, nextAxis);
        if (axisLengthSquared <= 1.0e-6) {
            break;
        }
        colorAxis = nextAxis * rsqrt(axisLengthSquared);
    }
    const float finalAxisLengthSquared = dot(colorAxis, colorAxis);
    colorAxis = finalAxisLengthSquared > 1.0e-6 ? (colorAxis * rsqrt(finalAxisLengthSquared))
                                                : float3(0.57735027, 0.57735027, 0.57735027);

    float minimumProjection = 1.0e9;
    float maximumProjection = -1.0e9;
    [unroll]
    for (uint texelIndex = 0u; texelIndex < 16u; ++texelIndex) {
        float3 colorValue;
        float unusedScalar;
        extractRotatedModeFiveChannels(blockTexels[texelIndex], rotationMode, colorValue, unusedScalar);
        const float projection = dot(colorValue - colorMean, colorAxis);
        minimumProjection = min(minimumProjection, projection);
        maximumProjection = max(maximumProjection, projection);
    }

    const float3 colorEndpointZero = clamp(colorMean + colorAxis * minimumProjection, 0.0, 255.0);
    const float3 colorEndpointOne = clamp(colorMean + colorAxis * maximumProjection, 0.0, 255.0);
    const uint3 quantizedColorZero = uint3(clamp(round(colorEndpointZero * (127.0 / 255.0)), 0.0, 127.0));
    const uint3 quantizedColorOne = uint3(clamp(round(colorEndpointOne * (127.0 / 255.0)), 0.0, 127.0));
    const float3 decodedColorZero = float3(unquantizeBc7SevenBitColorEndpoint(quantizedColorZero));
    const float3 decodedColorOne = float3(unquantizeBc7SevenBitColorEndpoint(quantizedColorOne));
    const uint quantizedAlphaZero = uint(clamp(round(scalarMinimum), 0.0, 255.0));
    const uint quantizedAlphaOne = uint(clamp(round(scalarMaximum), 0.0, 255.0));
    const float decodedAlphaZero = float(quantizedAlphaZero);
    const float decodedAlphaOne = float(quantizedAlphaOne);

    float3 colorPalette[4];
    float alphaPalette[4];
    [unroll]
    for (uint paletteSlot = 0u; paletteSlot < 4u; ++paletteSlot) {
        const uint weight = virtualTerrainBc7TwoBitWeights[paletteSlot];
        colorPalette[paletteSlot] = interpolateBc7UnormEightColorVector(decodedColorZero, decodedColorOne, weight);
        alphaPalette[paletteSlot] = interpolateBc7UnormEightScalar(decodedAlphaZero, decodedAlphaOne, weight);
    }

    uint colorIndices[16];
    uint alphaIndices[16];
    totalSquaredErrorOut = 0.0;
    [unroll]
    for (uint texelIndex = 0u; texelIndex < 16u; ++texelIndex) {
        float3 colorValue;
        float scalarValue;
        extractRotatedModeFiveChannels(blockTexels[texelIndex], rotationMode, colorValue, scalarValue);

        float bestColorError = 1.0e30;
        uint bestColorIndex = 0u;
        float bestScalarError = 1.0e30;
        uint bestScalarIndex = 0u;
        [unroll]
        for (uint paletteSlot = 0u; paletteSlot < 4u; ++paletteSlot) {
            const float3 colorDifference = colorValue - colorPalette[paletteSlot];
            const float colorError = dot(colorDifference, colorDifference);
            if (colorError < bestColorError) {
                bestColorError = colorError;
                bestColorIndex = paletteSlot;
            }
            const float scalarDifference = scalarValue - alphaPalette[paletteSlot];
            const float scalarError = scalarDifference * scalarDifference;
            if (scalarError < bestScalarError) {
                bestScalarError = scalarError;
                bestScalarIndex = paletteSlot;
            }
        }
        colorIndices[texelIndex] = bestColorIndex;
        alphaIndices[texelIndex] = bestScalarIndex;
        totalSquaredErrorOut += bestColorError + bestScalarError;
    }

    return packBc7ModeFiveBlock(rotationMode, quantizedColorZero, quantizedColorOne, quantizedAlphaZero,
                                quantizedAlphaOne, colorIndices, alphaIndices);
}
