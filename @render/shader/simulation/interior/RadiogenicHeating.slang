#pragma once

#include "simulation/DoubleSingleCommon.slang"

// The volumetric source heats the mantle and its ledger even with an insulated surface.
void applyRadiogenicMantleHeatingGpu(
    float radiogenicDeltaKelvin,
    inout float mantleDeltaHigh,
    inout float mantleDeltaLow,
    inout float cumulativeRadiogenicHigh,
    inout float cumulativeRadiogenicLow
) {
    if (radiogenicDeltaKelvin > 0.0) {
        addDoubleSingleFastMathSafe(mantleDeltaHigh, mantleDeltaLow, radiogenicDeltaKelvin);
        addDoubleSingleFastMathSafe(cumulativeRadiogenicHigh, cumulativeRadiogenicLow, radiogenicDeltaKelvin);
    }
}
