#pragma once

#include "simulation/radiation/RadiativeBudgetArithmetic.slang"

// Keep the column mass and the prior extraction in the same precision. Subtract the
// scaled high part before adding the scaled residue, so exhausted pools supply zero
// while melt smaller than one ULP of the total reservoir remains available.
float computeRemainingMantleMeltMassGpu(
    float2 columnSilicateMass,
    float poolMeltFraction,
    float2 previouslyExtractedMass
) {
    const float depletionMinusHighPotential = computeDoubleSingleProductResidual(
        previouslyExtractedMass.x, previouslyExtractedMass.y,
        columnSilicateMass.x, poolMeltFraction
    );
#ifdef DERIVEAN_DXIL
    precise float remainingMeltMass = columnSilicateMass.y * poolMeltFraction - depletionMinusHighPotential;
#else
    const float remainingMeltMass = fma(columnSilicateMass.y, poolMeltFraction, -depletionMinusHighPotential);
#endif
    return max(0.0, remainingMeltMass);
}
