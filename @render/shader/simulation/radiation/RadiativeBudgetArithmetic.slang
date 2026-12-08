#pragma once

// Fast-math-safe 48-bit residual (highValue + lowValue) - factorA * factorB.
// Under DXIL, HLSL `precise` 12-bit Dekker splitting (Dekker 1971) disables DXC fast-math
// reassociation with zero branches (#86, #128). On Metal / SPIR-V, explicit hardware `fma`
// evaluates `highValue - factorA * factorB` with single rounding in one instruction and blocks
// LLVM `-ffast-math` from factoring `factorA` or collapsing `highValue + lowValue` (#113).
float computeDoubleSingleProductResidual(
    float highValue,
    float lowValue,
    float factorA,
    float factorB
) {
#ifdef DERIVEAN_DXIL
    precise float factorAHigh = asfloat(asuint(factorA) & 0xFFFFF000u);
    precise float factorALow = factorA - factorAHigh;
    precise float factorBHigh = asfloat(asuint(factorB) & 0xFFFFF000u);
    precise float factorBLow = factorB - factorBHigh;
    precise float productHighHigh = factorAHigh * factorBHigh;
    precise float productHighLow = factorAHigh * factorBLow;
    precise float productLowHigh = factorALow * factorBHigh;
    precise float productLowLow = factorALow * factorBLow;
    precise float residual = highValue - productHighHigh;
    residual = residual - productHighLow;
    residual = residual - productLowHigh;
    residual = residual - productLowLow;
    residual = residual + lowValue;
    return residual;
#else
    return fma(-factorA, factorB, highValue) + lowValue;
#endif
}
