// Bit-exact BC7 (BPTC) Mode 6 and Mode 5 bitstream packers and hardware dequantization/interpolation primitives.
// Reference: Khronos Data Format Specification v1.3, Section 18.2 (BPTC / BC7 Modes 5 and 6); Microsoft Direct3D 11
// BC7 Format Mode Reference (docs/credits.md). Strictly <= 250 lines.
#pragma once

static const uint virtualTerrainBc7FourBitWeights[16] = {
    0u, 4u, 9u, 13u, 17u, 21u, 26u, 30u, 34u, 38u, 43u, 47u, 51u, 55u, 60u, 64u,
};

static const float virtualTerrainBc7FourBitWeightFractions[16] = {
    0.0 / 64.0,  4.0 / 64.0,  9.0 / 64.0,  13.0 / 64.0, 17.0 / 64.0, 21.0 / 64.0, 26.0 / 64.0, 30.0 / 64.0,
    34.0 / 64.0, 38.0 / 64.0, 43.0 / 64.0, 47.0 / 64.0, 51.0 / 64.0, 55.0 / 64.0, 60.0 / 64.0, 64.0 / 64.0,
};

static const uint virtualTerrainBc7TwoBitWeights[4] = {
    0u, 21u, 43u, 64u,
};

static const float virtualTerrainBc7TwoBitWeightFractions[4] = {
    0.0 / 64.0, 21.0 / 64.0, 43.0 / 64.0, 64.0 / 64.0,
};

// Reconstructs exact hardware-decoded 8-bit integer channel values in [0..255] for a BC7 interpolation weight [0..64].
float4 interpolateBc7UnormEightChannelVector(float4 endpointZero, float4 endpointOne, uint interpolationWeight) {
    const float weightFloat = float(interpolationWeight);
    const float inverseWeightFloat = float(64u - interpolationWeight);
    return floor((inverseWeightFloat * endpointZero + weightFloat * endpointOne + 32.0) * (1.0 / 64.0));
}

float3 interpolateBc7UnormEightColorVector(float3 endpointZero, float3 endpointOne, uint interpolationWeight) {
    const float weightFloat = float(interpolationWeight);
    const float inverseWeightFloat = float(64u - interpolationWeight);
    return floor((inverseWeightFloat * endpointZero + weightFloat * endpointOne + 32.0) * (1.0 / 64.0));
}

float interpolateBc7UnormEightScalar(float endpointZero, float endpointOne, uint interpolationWeight) {
    const float weightFloat = float(interpolationWeight);
    const float inverseWeightFloat = float(64u - interpolationWeight);
    return floor((inverseWeightFloat * endpointZero + weightFloat * endpointOne + 32.0) * (1.0 / 64.0));
}

// Unquantizes a 7-bit Mode 5 color endpoint to 8 bits via MSB bit replication per Khronos Data Format Spec v1.3.
uint3 unquantizeBc7SevenBitColorEndpoint(uint3 quantizedEndpoint) {
    return (quantizedEndpoint << 1u) | (quantizedEndpoint >> 6u);
}

// Packs BC7 Mode 6 (1 subset, RGBAP 7.7.7.7.1, 16 x 4-bit indices with texel-0 anchor MSB omitted -> 128 bits).
uint4 packBc7ModeSixBlock(uint4 quantizedEndpointZero, uint4 quantizedEndpointOne, uint parityBitZero, uint parityBitOne,
                          uint texelIndices[16]) {
    if ((texelIndices[0] & 8u) != 0u) {
        const uint4 swappedEndpoint = quantizedEndpointZero;
        quantizedEndpointZero = quantizedEndpointOne;
        quantizedEndpointOne = swappedEndpoint;
        const uint swappedParity = parityBitZero;
        parityBitZero = parityBitOne;
        parityBitOne = swappedParity;
        [unroll]
        for (uint texelIndex = 0u; texelIndex < 16u; ++texelIndex) {
            texelIndices[texelIndex] = 15u - texelIndices[texelIndex];
        }
    }

    const uint wordZero = 64u | (quantizedEndpointZero.x << 7u) | (quantizedEndpointOne.x << 14u) |
                          (quantizedEndpointZero.y << 21u) | ((quantizedEndpointOne.y & 0xFu) << 28u);
    const uint wordOne = (quantizedEndpointOne.y >> 4u) | (quantizedEndpointZero.z << 3u) |
                         (quantizedEndpointOne.z << 10u) | (quantizedEndpointZero.w << 17u) |
                         (quantizedEndpointOne.w << 24u) | ((parityBitZero & 1u) << 31u);
    const uint wordTwo = (parityBitOne & 1u) | ((texelIndices[0] & 7u) << 1u) | ((texelIndices[1] & 15u) << 4u) |
                         ((texelIndices[2] & 15u) << 8u) | ((texelIndices[3] & 15u) << 12u) |
                         ((texelIndices[4] & 15u) << 16u) | ((texelIndices[5] & 15u) << 20u) |
                         ((texelIndices[6] & 15u) << 24u) | ((texelIndices[7] & 15u) << 28u);
    const uint wordThree = (texelIndices[8] & 15u) | ((texelIndices[9] & 15u) << 4u) |
                           ((texelIndices[10] & 15u) << 8u) | ((texelIndices[11] & 15u) << 12u) |
                           ((texelIndices[12] & 15u) << 16u) | ((texelIndices[13] & 15u) << 20u) |
                           ((texelIndices[14] & 15u) << 24u) | ((texelIndices[15] & 15u) << 28u);
    return uint4(wordZero, wordOne, wordTwo, wordThree);
}

// Packs BC7 Mode 5 (1 subset, 2-bit rotation, RGB 7.7.7 + A 8.8, independent 2-bit color & scalar indices -> 128 bits).
uint4 packBc7ModeFiveBlock(uint rotationMode, uint3 quantizedColorZero, uint3 quantizedColorOne, uint quantizedAlphaZero,
                           uint quantizedAlphaOne, uint colorIndices[16], uint alphaIndices[16]) {
    if ((colorIndices[0] & 2u) != 0u) {
        const uint3 swappedColor = quantizedColorZero;
        quantizedColorZero = quantizedColorOne;
        quantizedColorOne = swappedColor;
        [unroll]
        for (uint texelIndex = 0u; texelIndex < 16u; ++texelIndex) {
            colorIndices[texelIndex] = 3u - colorIndices[texelIndex];
        }
    }
    if ((alphaIndices[0] & 2u) != 0u) {
        const uint swappedAlpha = quantizedAlphaZero;
        quantizedAlphaZero = quantizedAlphaOne;
        quantizedAlphaOne = swappedAlpha;
        [unroll]
        for (uint texelIndex = 0u; texelIndex < 16u; ++texelIndex) {
            alphaIndices[texelIndex] = 3u - alphaIndices[texelIndex];
        }
    }

    const uint wordZero = 32u | ((rotationMode & 3u) << 6u) | (quantizedColorZero.x << 8u) |
                          (quantizedColorOne.x << 15u) | (quantizedColorZero.y << 22u) |
                          ((quantizedColorOne.y & 7u) << 29u);
    const uint wordOne = (quantizedColorOne.y >> 3u) | (quantizedColorZero.z << 4u) | (quantizedColorOne.z << 11u) |
                         ((quantizedAlphaZero & 0xFFu) << 18u) | ((quantizedAlphaOne & 0x3Fu) << 26u);

    uint wordTwo = ((quantizedAlphaOne >> 6u) & 3u) | ((colorIndices[0] & 1u) << 2u);
    [unroll]
    for (uint texelIndex = 1u; texelIndex <= 14u; ++texelIndex) {
        wordTwo |= (colorIndices[texelIndex] & 3u) << (3u + (texelIndex - 1u) * 2u);
    }
    wordTwo |= (colorIndices[15] & 1u) << 31u;

    uint wordThree = ((colorIndices[15] >> 1u) & 1u) | ((alphaIndices[0] & 1u) << 1u);
    [unroll]
    for (uint texelIndex = 1u; texelIndex <= 15u; ++texelIndex) {
        wordThree |= (alphaIndices[texelIndex] & 3u) << (2u + (texelIndex - 1u) * 2u);
    }
    return uint4(wordZero, wordOne, wordTwo, wordThree);
}
