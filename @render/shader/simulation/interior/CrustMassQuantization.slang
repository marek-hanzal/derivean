#pragma once

#include "simulation/DoubleSingleCommon.slang"

void scaleDownNonNegativeDoubleSingleGpu(
    inout float valueHigh,
    inout float valueLow,
    float removalFraction
) {
    const float clampedFraction = clamp(removalFraction, 0.0, 1.0);
    if (clampedFraction >= 1.0) {
        valueHigh = 0.0;
        valueLow = 0.0;
        return;
    }
    if (clampedFraction <= 0.0) {
        return;
    }
    const float removalHigh = valueHigh * clampedFraction;
    const float removalLow = valueLow * clampedFraction;
    addDoubleSingleFastMathSafe(valueHigh, valueLow, -removalHigh);
    if (removalLow != 0.0) {
        addDoubleSingleFastMathSafe(valueHigh, valueLow, -removalLow);
    }
    if (valueHigh + valueLow <= 0.0) {
        valueHigh = 0.0;
        valueLow = 0.0;
    }
}

// Fast-math-safe downward-quantized FP32 crust mass addition (#95).
// Derives a single storable FP32 increment `actualAddedMassOut <= maximumExtractableMass` such that
// `newCrustMassOut == oldCrustMass + actualAddedMassOut` is stored directly into FP32 crust mass
// without fast-math `(a + b) - a -> b` folding and without round-to-nearest-even exceeding supply.
void computeQuantizedCrustMassAdditionGpu(
    float oldCrustMass,
    float maximumExtractableMass,
    out float newCrustMassOut,
    out float actualAddedMassOut
) {
    newCrustMassOut = oldCrustMass;
    actualAddedMassOut = 0.0;
    if (maximumExtractableMass <= 0.0) {
        return;
    }
    if (oldCrustMass <= 0.0) {
        newCrustMassOut = maximumExtractableMass;
        actualAddedMassOut = maximumExtractableMass;
        return;
    }
    const uint oldCrustMassBits = asuint(oldCrustMass);
    const int oldUnbiasedExponent = int((oldCrustMassBits >> 23u) & 255u) - 127;
    const float oldUnitInLastPlace = asfloat(uint(max(oldUnbiasedExponent - 23 + 127, 1)) << 23u);
    if (maximumExtractableMass < oldUnitInLastPlace) {
        return;
    }
    const float nextPowerOfTwo = asfloat(uint(min(oldUnbiasedExponent + 1 + 127, 254)) << 23u);
    const float headroomToNextBinade = nextPowerOfTwo - oldCrustMass;
    if (maximumExtractableMass <= headroomToNextBinade) {
        const float quantizedStepCount = floor(maximumExtractableMass / oldUnitInLastPlace);
        const float quantizedAddedMass = quantizedStepCount * oldUnitInLastPlace;
        if (quantizedAddedMass > 0.0) {
            newCrustMassOut = oldCrustMass + quantizedAddedMass;
            actualAddedMassOut = quantizedAddedMass;
        }
        return;
    }
    const float excessAboveNextPowerOfTwo = maximumExtractableMass - headroomToNextBinade;
    const float nextUnitInLastPlace = 2.0 * oldUnitInLastPlace;
    if (excessAboveNextPowerOfTwo <= oldCrustMass) {
        const float excessStepCount = floor(excessAboveNextPowerOfTwo / nextUnitInLastPlace);
        const float quantizedExcessMass = excessStepCount * nextUnitInLastPlace;
        const float candidateAddedMass = headroomToNextBinade + quantizedExcessMass;
        if (candidateAddedMass > 0.0 && candidateAddedMass <= maximumExtractableMass) {
            newCrustMassOut = nextPowerOfTwo + quantizedExcessMass;
            actualAddedMassOut = candidateAddedMass;
        }
        return;
    }
    const float rawSum = oldCrustMass + maximumExtractableMass;
    const uint rawSumBits = asuint(rawSum);
    const int sumUnbiasedExponent = int((rawSumBits >> 23u) & 255u) - 127;
    const float sumUnitInLastPlace = asfloat(uint(max(sumUnbiasedExponent - 23 + 127, 1)) << 23u);
    const float oldQuotient = floor(oldCrustMass / sumUnitInLastPlace) * sumUnitInLastPlace;
    const float oldRemainder = max(0.0, oldCrustMass - oldQuotient);
    const float extractQuotient = floor(maximumExtractableMass / sumUnitInLastPlace) * sumUnitInLastPlace;
    const float extractRemainder = max(0.0, maximumExtractableMass - extractQuotient);
    const float carryQuantum = ((oldRemainder + extractRemainder) >= sumUnitInLastPlace) ? sumUnitInLastPlace : 0.0;
    const float quantizedSum = oldQuotient + extractQuotient + carryQuantum;
    const float quantizedAddedMass = min(maximumExtractableMass, max(0.0, extractQuotient + (carryQuantum - oldRemainder)));
    if (quantizedSum > oldCrustMass && quantizedAddedMass > 0.0) {
        newCrustMassOut = quantizedSum;
        actualAddedMassOut = quantizedAddedMass;
    }
}
