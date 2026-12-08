#pragma once

#include "simulation/DoubleSingleCommon.slang"

// Fast-math-safe 12-bit mantissa truncation so 12-bit x 12-bit products fit exactly in IEEE-754 FP32 (24 bits).
float truncateFloatMantissa12Gpu(float value) {
    return asfloat(asuint(value) & 0xFFFFF000u);
}

// Subtracts exact surface energy (surfaceDepthDeltaTheta * rho_s * c_p,s) / C_u from 48-bit (mantleDeltaHigh, Low)
// using fast-math-safe 12x12-bit exact products so multi-kyr 2-layer GPU closure stays < 1e-11.
void subtractFastMathSafeSurfaceEnergyFromMantleGpu(
    float surfaceDepthDeltaTheta,
    float volumetricHeatCapacity,
    float4 inverseUpperHeatCapacitySplit,
    inout float mantleDeltaHigh,
    inout float mantleDeltaLow
) {
    const float sHi = truncateFloatMantissa12Gpu(surfaceDepthDeltaTheta);
    const float sLo = surfaceDepthDeltaTheta - sHi;
    const float vHi = truncateFloatMantissa12Gpu(volumetricHeatCapacity);
    const float vLo = volumetricHeatCapacity - vHi;

    const float e0 = sHi * vHi;
    const float eRem = (sHi * vLo + sLo * vHi) + (sLo * vLo);
    const float e0Hi = truncateFloatMantissa12Gpu(e0);
    const float e0Lo = e0 - e0Hi;
    const float eRemHi = truncateFloatMantissa12Gpu(eRem);
    const float eRemLo = eRem - eRemHi;

    const float invHi = inverseUpperHeatCapacitySplit.x;
    const float invMid = inverseUpperHeatCapacitySplit.y;
    const float invLow = inverseUpperHeatCapacitySplit.z;

    addDoubleSingleFastMathSafe(mantleDeltaHigh, mantleDeltaLow, -e0Hi * invHi);
    addDoubleSingleFastMathSafe(mantleDeltaHigh, mantleDeltaLow, -e0Lo * invHi);
    addDoubleSingleFastMathSafe(mantleDeltaHigh, mantleDeltaLow, -e0Hi * invMid);
    addDoubleSingleFastMathSafe(mantleDeltaHigh, mantleDeltaLow, -e0Lo * invMid);
    addDoubleSingleFastMathSafe(mantleDeltaHigh, mantleDeltaLow, -e0 * invLow);
    addDoubleSingleFastMathSafe(mantleDeltaHigh, mantleDeltaLow, -eRemHi * invHi);
    addDoubleSingleFastMathSafe(mantleDeltaHigh, mantleDeltaLow, -eRemLo * invHi);
    addDoubleSingleFastMathSafe(mantleDeltaHigh, mantleDeltaLow, -eRem * invMid);
}
