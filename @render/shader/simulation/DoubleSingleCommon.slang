#pragma once

// Magnitude-ordered FastTwoSum (Dekker 1971, docs/credits.md).
float2 splitDoubleSingleSum(float first, float second) {
    const bool firstHasGreaterMagnitude = abs(first) >= abs(second);
    const float larger = firstHasGreaterMagnitude ? first : second;
    const float smaller = firstHasGreaterMagnitude ? second : first;
    precise float roundedSum = larger + smaller;
#ifdef DERIVEAN_DXIL
    precise float absorbedIncrement = roundedSum - larger;
#else
    // Slang's Metal output has no precise qualifier. Fusing the subtraction of the signed
    // magnitude preserves the rounded intermediate under Metal fast-math reassociation.
    const uint floatSignMask = 0x80000000u;
    const float oppositeSign = asfloat(asuint(-1.0f) ^ (asuint(larger) & floatSignMask));
    const float absorbedIncrement = fma(oppositeSign, abs(larger), roundedSum);
#endif
    precise float residue = smaller - absorbedIncrement;
    return float2(roundedSum, residue);
}

// Split the increment before merging the saved residue so a large transfer preserves
// the roundoff of the leading sum. A second split normalizes the final pair across
// exponent changes, including nearly complete cancellation of the leading words.
void addDoubleSingleFastMathSafe(inout float highPart, inout float lowPart, float increment) {
    const float2 sumWithIncrement = splitDoubleSingleSum(highPart, increment);
    precise float residualSum = sumWithIncrement.y + lowPart;
    const float2 normalized = splitDoubleSingleSum(sumWithIncrement.x, residualSum);
    highPart = normalized.x;
    lowPart = normalized.y;
}

// Rounds a normalized double-single pair onto the exact IEEE-754 binary64 (53-bit) grid in pure FP32
// and eliminates -0.0 so GPU -> double -> GPU snapshot round-trips are bit-identical across backends (#385).
float2 canonicalizeDoubleSingleForDoubleRoundTripGpu(float2 value) {
    float2 normalized = splitDoubleSingleSum(value.x, value.y);
    if (normalized.x == 0.0) {
        return float2(0.0, 0.0);
    }
    if (normalized.y == 0.0) {
        return float2(normalized.x, 0.0);
    }
    const uint highBits = asuint(normalized.x);
    const uint biasedHighExponent = (highBits >> 23u) & 0xFFu;
    if (biasedHighExponent == 0u || biasedHighExponent == 255u) {
        return normalized;
    }
    const int highExponent = int(biasedHighExponent) - 127;
    const bool dropsBinade =
        ((highBits & 0x7FFFFFu) == 0u) && (((highBits ^ asuint(normalized.y)) & 0x80000000u) != 0u);
    const int biasExponent = highExponent - (dropsBinade ? 30 : 29);
    if (biasExponent < -126) {
        return normalized;
    }
    const float unitBias = ldexp(1.0, biasExponent);
    if (abs(normalized.y) < unitBias) {
        const float signedBias = (normalized.y >= 0.0) ? unitBias : -unitBias;
        precise float biasedSum = signedBias + normalized.y;
#ifdef DERIVEAN_DXIL
        precise float roundedLow = biasedSum - signedBias;
#else
        const uint floatSignMask = 0x80000000u;
        const float oppositeSign = asfloat(asuint(-1.0f) ^ (asuint(signedBias) & floatSignMask));
        const float roundedLow = fma(oppositeSign, abs(signedBias), biasedSum);
#endif
        normalized.y = (roundedLow == 0.0) ? 0.0 : roundedLow;
    }
    return normalized;
}
