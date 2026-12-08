#pragma once

#include "simulation/DoubleSingleCommon.slang"
#include "simulation/atmosphere/AtmosphereDoubleSingleMath.slang"
#include "simulation/atmosphere/PlanetAtmosphereCellState.slang"
#include "simulation/atmosphere/PlanetAtmosphereTracerCellState.slang"
#include "simulation/atmosphere/PlanetAtmosphereTracerLimiter.slang"
#include "simulation/interior/StableExponentialAndLogarithm.slang"

// Shared 2-layer conservative SCVT atmospheric tracer transport helpers (#385; Zalesak 1979; LeVeque 2002).
// Enforces the docs/world-authority.md airless-layer guard (airMass <= 0 rejects airborne injection),
// 48-bit double-single mass/enthalpy conservation, Zalesak (1979) positivity-preserving FCT bounds,
// and exact exponential gravitational sedimentation / stratospheric removal.

void loadEffectiveSuspendedTracerLayerStateGpu(
    float layerAirMassKilogramsPerSquareMeter, float2 storedMassDoubleSingle, float2 storedEnthalpyDoubleSingle,
    float pendingSourceMass, float pendingSourceEnthalpy,
    out float2 effectiveMassDoubleSingleOut, out float2 effectiveEnthalpyDoubleSingleOut
) {
    effectiveMassDoubleSingleOut = storedMassDoubleSingle;
    effectiveEnthalpyDoubleSingleOut = storedEnthalpyDoubleSingle;
    if (layerAirMassKilogramsPerSquareMeter <= 0.0) {
        return;
    }
    const float acceptedPendingMass = max(pendingSourceMass, 0.0);
    if (acceptedPendingMass > 0.0) {
        addDoubleSingleFastMathSafe(effectiveMassDoubleSingleOut.x, effectiveMassDoubleSingleOut.y, acceptedPendingMass);
    }
    const float effectiveMass = max(0.0, effectiveMassDoubleSingleOut.x + effectiveMassDoubleSingleOut.y);
    const float acceptedPendingEnthalpy = max(pendingSourceEnthalpy, 0.0);
    if (acceptedPendingEnthalpy > 0.0 && effectiveMass > 0.0) {
        addDoubleSingleFastMathSafe(effectiveEnthalpyDoubleSingleOut.x, effectiveEnthalpyDoubleSingleOut.y, acceptedPendingEnthalpy);
    }
}

void consumePendingTracerLayerSourceGpu(
    float layerAirMassKilogramsPerSquareMeter, float pendingSourceMass, float pendingSourceEnthalpy,
    inout float2 suspendedMassDoubleSingle, inout float2 suspendedEnthalpyDoubleSingle,
    inout float2 cumulativeSourceMassDoubleSingle, inout float2 cumulativeSourceEnthalpyDoubleSingle
) {
    if (layerAirMassKilogramsPerSquareMeter <= 0.0) {
        return;
    }
    const float acceptedMass = max(pendingSourceMass, 0.0);
    if (acceptedMass > 0.0) {
        addDoubleSingleFastMathSafe(suspendedMassDoubleSingle.x, suspendedMassDoubleSingle.y, acceptedMass);
        addDoubleSingleFastMathSafe(cumulativeSourceMassDoubleSingle.x, cumulativeSourceMassDoubleSingle.y, acceptedMass);
    }
    const float postMass = max(0.0, suspendedMassDoubleSingle.x + suspendedMassDoubleSingle.y);
    const float acceptedEnthalpy = max(pendingSourceEnthalpy, 0.0);
    if (acceptedEnthalpy > 0.0 && postMass > 0.0) {
        addDoubleSingleFastMathSafe(suspendedEnthalpyDoubleSingle.x, suspendedEnthalpyDoubleSingle.y, acceptedEnthalpy);
        addDoubleSingleFastMathSafe(cumulativeSourceEnthalpyDoubleSingle.x, cumulativeSourceEnthalpyDoubleSingle.y, acceptedEnthalpy);
    }
}

void consumePendingTracerSourcesGpu(
    float lowerLayerAirMassKilogramsPerSquareMeter,
    float upperLayerAirMassKilogramsPerSquareMeter,
    inout PlanetAtmosphereTracerCellState tracerState
) {
    float2 lowerMass = tracerState.lowerSuspendedMassAndEnthalpyDoubleSingle.xy;
    float2 lowerEnthalpy = tracerState.lowerSuspendedMassAndEnthalpyDoubleSingle.zw;
    float2 upperMass = tracerState.upperSuspendedMassAndEnthalpyDoubleSingle.xy;
    float2 upperEnthalpy = tracerState.upperSuspendedMassAndEnthalpyDoubleSingle.zw;
    float2 lowerSourceMass = tracerState.cumulativeSourceMassDoubleSingle.xy;
    float2 upperSourceMass = tracerState.cumulativeSourceMassDoubleSingle.zw;
    float2 lowerSourceEnthalpy = tracerState.cumulativeSourceEnthalpyDoubleSingle.xy;
    float2 upperSourceEnthalpy = tracerState.cumulativeSourceEnthalpyDoubleSingle.zw;

    consumePendingTracerLayerSourceGpu(
        lowerLayerAirMassKilogramsPerSquareMeter,
        tracerState.pendingLayerTracerSources.x, tracerState.pendingLayerTracerSources.y,
        lowerMass, lowerEnthalpy, lowerSourceMass, lowerSourceEnthalpy
    );
    consumePendingTracerLayerSourceGpu(
        upperLayerAirMassKilogramsPerSquareMeter,
        tracerState.pendingLayerTracerSources.z, tracerState.pendingLayerTracerSources.w,
        upperMass, upperEnthalpy, upperSourceMass, upperSourceEnthalpy
    );

    tracerState.lowerSuspendedMassAndEnthalpyDoubleSingle = float4(lowerMass, lowerEnthalpy);
    tracerState.upperSuspendedMassAndEnthalpyDoubleSingle = float4(upperMass, upperEnthalpy);
    tracerState.cumulativeSourceMassDoubleSingle = float4(lowerSourceMass, upperSourceMass);
    tracerState.cumulativeSourceEnthalpyDoubleSingle = float4(lowerSourceEnthalpy, upperSourceEnthalpy);
    // Clear pending channels unconditionally so rejected airless sources cannot linger.
    tracerState.pendingLayerTracerSources = float4(0.0, 0.0, 0.0, 0.0);
}

// 48-bit mixing ratio q = m_tracer / m_air so uniform q_0 across varying air pressures cancels identically.
float2 computeTracerMixingRatioDoubleSingleGpu(
    float2 tracerMassDoubleSingle,
    float2 airMassDoubleSingle
) {
    const float airMass = airMassDoubleSingle.x + airMassDoubleSingle.y;
    const float tracerMass = tracerMassDoubleSingle.x + tracerMassDoubleSingle.y;
    if (airMass <= 0.0 || tracerMass <= 0.0) {
        return float2(0.0, 0.0);
    }
    return divideDoubleSinglePairGpu(tracerMassDoubleSingle, airMassDoubleSingle);
}

float2 minimumDoubleSinglePairGpu(float2 firstValue, float2 secondValue) {
    const float2 difference = subtractDoubleSinglePairGpu(firstValue, secondValue);
    return ((difference.x + difference.y) < 0.0) ? firstValue : secondValue;
}

float2 maximumDoubleSinglePairGpu(float2 firstValue, float2 secondValue) {
    const float2 difference = subtractDoubleSinglePairGpu(firstValue, secondValue);
    return ((difference.x + difference.y) > 0.0) ? firstValue : secondValue;
}

static const float kMinimumAdvectableTracerMassKilogramsPerSquareMeter = 1.0e-30;

// Computes low-order upwind mass flux and Zalesak (1979) antidiffusive mass flux sharing exact air flux.
// Forces antidiffusive flux to zero across gas-vacuum fronts and subnormal-mass tails (<= 1e-30 kg/m^2)
// so uniform mixing ratio q == q_0 stays exact and donor specific enthalpy never divides by subnormal mass.
void computeTracerLayerEdgeFluxPairGpu(
    float airMassFluxKilogramsPerSecond,
    float firstAirMass,
    float secondAirMass,
    float firstTracerMass,
    float secondTracerMass,
    float2 firstMixingRatioDoubleSingle,
    float2 secondMixingRatioDoubleSingle,
    out float lowOrderMassFluxOut,
    out float antidiffusiveMassFluxOut
) {
    lowOrderMassFluxOut = 0.0;
    antidiffusiveMassFluxOut = 0.0;
    if (airMassFluxKilogramsPerSecond == 0.0) {
        return;
    }
    const bool flowFirstToSecond = (airMassFluxKilogramsPerSecond > 0.0);
    const float donorTracerMass = flowFirstToSecond ? firstTracerMass : secondTracerMass;
    if (donorTracerMass <= kMinimumAdvectableTracerMassKilogramsPerSquareMeter) {
        return;
    }
    const float2 donorRatio = flowFirstToSecond ? firstMixingRatioDoubleSingle : secondMixingRatioDoubleSingle;
    lowOrderMassFluxOut = (donorRatio.x + donorRatio.y) * airMassFluxKilogramsPerSecond;
    if (firstAirMass <= 0.0 || secondAirMass <= 0.0 ||
        firstTracerMass <= kMinimumAdvectableTracerMassKilogramsPerSquareMeter ||
        secondTracerMass <= kMinimumAdvectableTracerMassKilogramsPerSquareMeter) {
        return;
    }
    const float2 ratioDifference = subtractDoubleSinglePairGpu(secondMixingRatioDoubleSingle, firstMixingRatioDoubleSingle);
    const float signedHalfDifference = flowFirstToSecond
        ? (0.5 * (ratioDifference.x + ratioDifference.y))
        : (-0.5 * (ratioDifference.x + ratioDifference.y));
    antidiffusiveMassFluxOut = signedHalfDifference * airMassFluxKilogramsPerSecond;
}

// Computes Zalesak (1979) admissibility factors R+, R- in [0, 1] in 48-bit double-single with donor-outflow cap
// ensuring uniform mixing ratio q == q_0 holds across 15 orders of magnitude in air mass and m, E >= 0 unconditionally.
void computeZalesakCellAdmissibilityFactorsGpu(
    float initialTracerMass,
    float2 lowOrderTracerMassDoubleSingle,
    float2 postAdvectionAirMassDoubleSingle,
    float totalLowOrderOutflowMass,
    float2 minimumLocalMixingRatioDoubleSingle,
    float2 maximumLocalMixingRatioDoubleSingle,
    float sumAntidiffusiveInflowMass,
    float sumAntidiffusiveOutflowMass,
    out float positiveFactorOut,
    out float negativeFactorOut
) {
    if ((postAdvectionAirMassDoubleSingle.x + postAdvectionAirMassDoubleSingle.y) <= 0.0) {
        positiveFactorOut = 0.0;
        negativeFactorOut = 0.0;
        return;
    }
    const float2 maximumAllowedMass = multiplyDoubleSinglePairGpu(
        postAdvectionAirMassDoubleSingle, maximumLocalMixingRatioDoubleSingle
    );
    const float2 minimumAllowedMass = multiplyDoubleSinglePairGpu(
        postAdvectionAirMassDoubleSingle, minimumLocalMixingRatioDoubleSingle
    );
    const float2 allowableIncreasePair = subtractDoubleSinglePairGpu(maximumAllowedMass, lowOrderTracerMassDoubleSingle);
    const float2 mixingDecreasePair = subtractDoubleSinglePairGpu(lowOrderTracerMassDoubleSingle, minimumAllowedMass);
    const float allowableIncrease = max(0.0, allowableIncreasePair.x + allowableIncreasePair.y);
    const float mixingAllowableDecrease = max(0.0, mixingDecreasePair.x + mixingDecreasePair.y);
    const float donorAllowableDecrease = 0.9999 * max(0.0, initialTracerMass - totalLowOrderOutflowMass);
    const float allowableDecrease = min(mixingAllowableDecrease, donorAllowableDecrease);

    positiveFactorOut = (sumAntidiffusiveInflowMass > 0.0)
        ? clamp(allowableIncrease / sumAntidiffusiveInflowMass, 0.0, 1.0)
        : 0.0;
    negativeFactorOut = (sumAntidiffusiveOutflowMass > 0.0)
        ? clamp(allowableDecrease / sumAntidiffusiveOutflowMass, 0.0, 1.0)
        : 0.0;
}

// Symmetric Zalesak (1979) edge antidiffusion factor C_e depending solely on (firstCell, secondCell, antidiffusiveFlux).
float resolveSymmetricZalesakEdgeFactorGpu(
    float antidiffusiveMassFlux,
    float firstPositiveFactor,
    float firstNegativeFactor,
    float secondPositiveFactor,
    float secondNegativeFactor
) {
    if (antidiffusiveMassFlux > 0.0) {
        return min(firstNegativeFactor, secondPositiveFactor);
    }
    if (antidiffusiveMassFlux < 0.0) {
        return min(secondNegativeFactor, firstPositiveFactor);
    }
    return 0.0;
}

// Exact 48-bit conservative exponential sedimentation/removal transfer from suspended -> sink reservoir.
void applyConservativeTracerRemovalGpu(
    float deltaSeconds,
    float removalTimescaleSeconds,
    inout float2 suspendedMassDoubleSingle,
    inout float2 suspendedEnthalpyDoubleSingle,
    inout float2 sinkMassDoubleSingle,
    inout float2 sinkEnthalpyDoubleSingle
) {
    if (deltaSeconds <= 0.0 || removalTimescaleSeconds <= 0.0) {
        return;
    }
    if ((suspendedMassDoubleSingle.x + suspendedMassDoubleSingle.y) <= 0.0) {
        return;
    }
    const float removalFraction = clamp(computeOneMinusExpMinusXGpu(deltaSeconds / removalTimescaleSeconds), 0.0, 1.0);
    if (removalFraction <= 0.0) {
        return;
    }
    if (removalFraction >= 1.0) {
        sinkMassDoubleSingle = addDoubleSinglePairGpu(sinkMassDoubleSingle, suspendedMassDoubleSingle);
        sinkEnthalpyDoubleSingle = addDoubleSinglePairGpu(sinkEnthalpyDoubleSingle, suspendedEnthalpyDoubleSingle);
        suspendedMassDoubleSingle = float2(0.0, 0.0);
        suspendedEnthalpyDoubleSingle = float2(0.0, 0.0);
        return;
    }
    const float2 fractionDoubleSingle = float2(removalFraction, 0.0);
    const float2 removedMassDoubleSingle = multiplyDoubleSinglePairGpu(fractionDoubleSingle, suspendedMassDoubleSingle);
    const float2 removedEnthalpyDoubleSingle =
        multiplyDoubleSinglePairGpu(fractionDoubleSingle, suspendedEnthalpyDoubleSingle);
    suspendedMassDoubleSingle = subtractDoubleSinglePairGpu(suspendedMassDoubleSingle, removedMassDoubleSingle);
    sinkMassDoubleSingle = addDoubleSinglePairGpu(sinkMassDoubleSingle, removedMassDoubleSingle);
    if ((removedEnthalpyDoubleSingle.x + removedEnthalpyDoubleSingle.y) > 0.0) {
        suspendedEnthalpyDoubleSingle =
            subtractDoubleSinglePairGpu(suspendedEnthalpyDoubleSingle, removedEnthalpyDoubleSingle);
        sinkEnthalpyDoubleSingle = addDoubleSinglePairGpu(sinkEnthalpyDoubleSingle, removedEnthalpyDoubleSingle);
    }
}
