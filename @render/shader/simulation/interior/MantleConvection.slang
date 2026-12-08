#pragma once

#include "simulation/DoubleSingleCommon.slang"
#include "simulation/interior/StableExponentialAndLogarithm.slang"

void advanceBroadInhibitionRelaxationGpu(
    float4 twoLayerParameters,
    float4 rayleighBenardParameters,
    float upperMantleDeltaHigh,
    float upperMantleDeltaLow,
    float deltaSeconds,
    inout float broadUpperMantleDeltaHigh,
    inout float broadUpperMantleDeltaLow
) {
    const float broadDiffusivity = twoLayerParameters.w;
    const float broadLengthMeters = rayleighBenardParameters.x;
    if (deltaSeconds <= 0.0 || broadDiffusivity <= 0.0 || broadLengthMeters <= 0.0) {
        return;
    }
    const float safeLength = max(broadLengthMeters, 1.0);
    const float inverseTau = broadDiffusivity / (safeLength * safeLength);
    const float relaxationFactor = computeOneMinusExpMinusXGpu(inverseTau * deltaSeconds);
    const float deltaDifference =
        (upperMantleDeltaHigh - broadUpperMantleDeltaHigh) +
        (upperMantleDeltaLow - broadUpperMantleDeltaLow);
    const float broadIncrement = relaxationFactor * deltaDifference;
    if (broadIncrement != 0.0) {
        addDoubleSingleFastMathSafe(broadUpperMantleDeltaHigh, broadUpperMantleDeltaLow, broadIncrement);
    }
}

void advanceTwoLayerRayleighBenardVerticalExchangeGpu(
    float4 reservoirParameters,
    float4 twoLayerParameters,
    float4 rayleighBenardParameters,
    float4 rayleighPhysicsParameters,
    float broadUpperMantleDeltaHigh,
    float broadUpperMantleDeltaLow,
    float deltaSeconds,
    inout float upperMantleDeltaHigh,
    inout float upperMantleDeltaLow,
    inout float lowerMantleDeltaHigh,
    inout float lowerMantleDeltaLow,
    out float replenishedUpperMantleFractionOut
) {
    replenishedUpperMantleFractionOut = 0.0;
    const float totalHeatCapacity = reservoirParameters.z;
    const float upperFraction = clamp(twoLayerParameters.x, 0.01, 0.99);
    const float lowerFraction = 1.0 - upperFraction;
    const float rayleighPrefactor = rayleighBenardParameters.y;
    const float plumeConductanceRef = rayleighBenardParameters.z;
    const float plumeConductanceMax = max(rayleighBenardParameters.w, 0.0);
    if (deltaSeconds <= 0.0 || totalHeatCapacity <= 0.0 || rayleighPrefactor <= 0.0 || plumeConductanceRef <= 0.0) {
        return;
    }
    const float upperDelta = upperMantleDeltaHigh + upperMantleDeltaLow;
    const float lowerDelta = lowerMantleDeltaHigh + lowerMantleDeltaLow;
    const float broadDelta = broadUpperMantleDeltaHigh + broadUpperMantleDeltaLow;
    const float verticalDeltaT = (lowerMantleDeltaHigh - upperMantleDeltaHigh) + (lowerMantleDeltaLow - upperMantleDeltaLow);
    const float upperReferenceDelta = twoLayerParameters.y - reservoirParameters.x;
    const float regionalPlumeHeating = max(broadDelta - upperReferenceDelta, 0.0);
    const float inhibitionExcess = max(rayleighPhysicsParameters.w - 1.0, 0.0);
    const float buoyancyAnomaly =
        ((upperMantleDeltaHigh - broadUpperMantleDeltaHigh) + (upperMantleDeltaLow - broadUpperMantleDeltaLow)) -
        inhibitionExcess * regionalPlumeHeating;
    if (verticalDeltaT <= 0.0 || buoyancyAnomaly <= 0.0) {
        return;
    }
    // Physical local Rayleigh number with Frank-Kamenetskii viscosity (Rayleigh 1916; Chandrasekhar 1961; Solomatov 2000).
    const float upperTemp = reservoirParameters.x + upperDelta;
    const float viscScale = max(rayleighPhysicsParameters.y, 1.0);
    const float viscosityFactor = exp(clamp((twoLayerParameters.y - upperTemp) / viscScale, -6.0, 6.0));
    const float localRayleigh = (rayleighPrefactor * verticalDeltaT) / viscosityFactor;
    const float criticalRayleigh = max(rayleighPhysicsParameters.x, 1.0);
    if (localRayleigh <= criticalRayleigh) {
        return;
    }
    // Malkus-Veronis linear onset crossing over to Nu ~ Ra^(1/3) at high supercriticality.
    const float supercriticalEpsilon = (localRayleigh - criticalRayleigh) / criticalRayleigh;
    const float rayleighSupercriticality =
        supercriticalEpsilon / (1.0 + pow(supercriticalEpsilon, 2.0 / 3.0));
    const float anomalyScale = max(rayleighPhysicsParameters.z, 1.0);
    const float normalizedAnomaly = buoyancyAnomaly / anomalyScale;
    const float conduitConductance = min(
        rayleighSupercriticality * plumeConductanceRef * normalizedAnomaly,
        plumeConductanceMax
    );
    if (conduitConductance <= 0.0) {
        return;
    }
    const float reducedHeatCapacity = upperFraction * lowerFraction * totalHeatCapacity;
    const float relaxationFactor =
        computeOneMinusExpMinusXGpu((conduitConductance * deltaSeconds) / max(reducedHeatCapacity, 1.0));
    // Physical lower-to-upper asthenosphere mass-replacement fraction driving fresh mantle melt replenishment:
    //   M_upper * c_p * dT_upper = dM_upwell * c_p * (T_lower - T_upper)
    //   => dM_upwell / M_upper = upperIncrement / verticalDeltaT = lowerFraction * relaxationFactor.
    replenishedUpperMantleFractionOut = lowerFraction * relaxationFactor;
    const float exchangeDelta = verticalDeltaT * relaxationFactor;
    const float upperIncrement = lowerFraction * exchangeDelta;
    const float lowerDecrement = upperFraction * exchangeDelta;
    if (upperIncrement != 0.0) {
        addDoubleSingleFastMathSafe(upperMantleDeltaHigh, upperMantleDeltaLow, upperIncrement);
    }
    if (lowerDecrement != 0.0) {
        addDoubleSingleFastMathSafe(lowerMantleDeltaHigh, lowerMantleDeltaLow, -lowerDecrement);
    }
}
