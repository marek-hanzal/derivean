#pragma once

#include "simulation/WideUnsignedMultiply.slang"

// Unsigned Q64.32 seconds, most significant word first. The fraction resolves
// 2^-32 seconds throughout the geological range, with integer carries between GPU steps.
uint3 addCrustAgeDurationGpu(uint3 ageWords, uint3 durationWords) {
    const uint fraction = ageWords.z + durationWords.z;
    const uint fractionCarry = uint(fraction < ageWords.z);
    const uint lowerWholeSeconds = ageWords.y + durationWords.y;
    const uint lowerWithCarry = lowerWholeSeconds + fractionCarry;
    const uint wholeSecondsCarry = uint(lowerWholeSeconds < ageWords.y || lowerWithCarry < lowerWholeSeconds);

    const uint upperWholeSeconds = ageWords.x + durationWords.x;
    const uint upperWithCarry = upperWholeSeconds + wholeSecondsCarry;
    if (upperWholeSeconds < ageWords.x || upperWithCarry < upperWholeSeconds) {
        return uint3(0xFFFFFFFFu);
    }
    return uint3(upperWithCarry, lowerWithCarry, fraction);
}

uint3 retainCrustAgeFractionGpu(uint3 ageWords, float survivingFraction) {
    if (survivingFraction >= 1.0) {
        return ageWords;
    }

    // Multiply by the exact binary32 significand before shifting by its exponent.
    // The result is truncated by less than one fractional age quantum.
    const uint fractionBits = asuint(survivingFraction);
    const uint significand = (fractionBits & 0x007FFFFFu) | 0x00800000u;
    const uint shift = 150u - (fractionBits >> 23u);
    if (shift >= 128u) {
        return uint3(0u);
    }

    uint4 product = uint4(0u);
    uint fractionCarry, lowerWholeSecondsCarry, upperWholeSecondsCarry;
    multiplyUnsigned32x32To64Gpu(ageWords.z, significand, fractionCarry, product.x);
    multiplyUnsigned32x32To64Gpu(ageWords.y, significand, lowerWholeSecondsCarry, product.y);
    multiplyUnsigned32x32To64Gpu(ageWords.x, significand, upperWholeSecondsCarry, product.z);
    product.y += fractionCarry;
    const uint middleCarry = uint(product.y < fractionCarry);
    const uint carryIntoUpperWholeSeconds = lowerWholeSecondsCarry + middleCarry;
    product.z += carryIntoUpperWholeSeconds;
    product.w = upperWholeSecondsCarry + uint(product.z < carryIntoUpperWholeSeconds);

    const uint wordShift = shift >> 5u;
    const uint bitShift = shift & 31u;
    uint3 scaledAgeWords = uint3(0u);
    [unroll]
    for (uint wordIndex = 0u; wordIndex < 3u; ++wordIndex) {
        const uint sourceWordIndex = wordIndex + wordShift;
        if (sourceWordIndex < 4u) {
            uint word = product[sourceWordIndex] >> bitShift;
            if (bitShift != 0u && sourceWordIndex < 3u) {
                word |= product[sourceWordIndex + 1u] << (32u - bitShift);
            }
            scaledAgeWords[2u - wordIndex] = word;
        }
    }
    return scaledAgeWords;
}
