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
