#pragma once

#include "simulation/DoubleSingleCommon.slang"

// Fast-math-safe 48-bit product (high, low) = factorA * factorB + residualTerm using exact 12-bit mantissa
// splitting (Dekker 1971, including the Veltkamp split, #86).
void computeDoubleSingleProductPlusResidual(
    float factorA,
    float factorB,
    float residualTerm,
    out float highOut,
    out float lowOut
) {
    const float factorAHigh = asfloat(asuint(factorA) & 0xFFFFF000u);
    const float factorALow = factorA - factorAHigh;
    const float factorBHigh = asfloat(asuint(factorB) & 0xFFFFF000u);
    const float factorBLow = factorB - factorBHigh;
    highOut = factorAHigh * factorBHigh;
    lowOut = 0.0;
    addDoubleSingleFastMathSafe(highOut, lowOut, factorAHigh * factorBLow + factorALow * factorBHigh);
    addDoubleSingleFastMathSafe(highOut, lowOut, factorALow * factorBLow);
    addDoubleSingleFastMathSafe(highOut, lowOut, residualTerm);
}
