#pragma once

#include "simulation/DoubleSingleCommon.slang"
#include "simulation/radiation/RadiativeEquilibrium.slang"
#include "simulation/radiation/RadiativeTemperatureStep.slang"

float computeRadiativeTemperatureDropKelvin(
    float initialTemperatureKelvin,
    float thermalEmissivity,
    float inverseVolumetricHeatCapacity,
    float thermalLayerDepthMeters,
    float spaceTemperatureKelvin,
    float deltaSeconds
) {
    if (deltaSeconds <= 0.0 || thermalEmissivity <= 0.0 ||
        inverseVolumetricHeatCapacity <= 0.0 || thermalLayerDepthMeters <= 0.0) {
        return 0.0;
    }
    const float clampedSpaceTemperatureKelvin = max(spaceTemperatureKelvin, 0.0);
    if (initialTemperatureKelvin <= clampedSpaceTemperatureKelvin) {
        return 0.0;
    }
    const float coolingRateCoefficient =
        (thermalEmissivity * kStefanBoltzmannConstantWattsPerSquareMeterKelvinFourth * inverseVolumetricHeatCapacity) /
        thermalLayerDepthMeters;
    const float temperatureDeltaKelvin = computeSinglePhaseRadiativeTemperatureDeltaKelvinGpu(
        initialTemperatureKelvin,
        clampedSpaceTemperatureKelvin,
        coolingRateCoefficient,
        deltaSeconds
    );
    return max(0.0, -temperatureDeltaKelvin);
}

// Cancellation-free signed net outgoing Stefan-Boltzmann radiative flux:
//   q = eps * sigma * (T - T_bg)(T + T_bg)(T^2 + T_bg^2)
// Positive for T > T_bg (net radiative cooling), negative for T < T_bg (net radiative background warming),
// preserving full 24-bit FP32 mantissa precision near equilibrium (Sterbenz 1974; Higham 2002; #133).
float computeOutgoingRadiativeFluxWattsPerSquareMeter(
    float thermalEmissivity,
    float temperatureKelvin,
    float spaceTemperatureKelvin
) {
    if (thermalEmissivity <= 0.0) {
        return 0.0;
    }
    const float clampedSpaceTemperatureKelvin = max(spaceTemperatureKelvin, 0.0);
    const float clampedTemperatureKelvin = max(temperatureKelvin, 0.0);
    const float temperatureDifference = clampedTemperatureKelvin - clampedSpaceTemperatureKelvin;
    if (temperatureDifference == 0.0) {
        return 0.0;
    }
    const float temperatureSum = clampedTemperatureKelvin + clampedSpaceTemperatureKelvin;
    const float sumOfSquares =
        clampedTemperatureKelvin * clampedTemperatureKelvin +
        clampedSpaceTemperatureKelvin * clampedSpaceTemperatureKelvin;
    return thermalEmissivity * kStefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
           ((temperatureDifference * temperatureSum) * sumOfSquares);
}

// Applies radiative enthalpy drop symmetrically to both double-single registers:
//   (H_hi, H_lo) -= appliedDrop,  (R_hi, R_lo) += appliedDrop
// guaranteeing 48-bit precision for both immediate cooling and lifetime energy closure across any dt.
void applyDoubleSingleRadiativeCooling(
    inout float enthalpyHigh,
    inout float enthalpyLow,
    inout float radiatedHigh,
    inout float radiatedLow,
    float minimumEnthalpy,
    float requestedRadiatedEnthalpy
) {
    if (requestedRadiatedEnthalpy <= 0.0) {
        return;
    }
    const float maximumAvailableRadiation = max(0.0, (enthalpyHigh - minimumEnthalpy) + enthalpyLow);
    const float appliedRadiatedEnthalpy = min(requestedRadiatedEnthalpy, maximumAvailableRadiation);
    if (appliedRadiatedEnthalpy <= 0.0) {
        return;
    }
    addDoubleSingleFastMathSafe(enthalpyHigh, enthalpyLow, -appliedRadiatedEnthalpy);
    addDoubleSingleFastMathSafe(radiatedHigh, radiatedLow, appliedRadiatedEnthalpy);
}
