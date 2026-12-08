#pragma once

#include "simulation/DoubleSingleCommon.slang"
#include "simulation/interior/StableExponentialAndLogarithm.slang"

// Hydrostatic Exner pressure ratio (p_upper / p_lower)^kappa = (m_upper / (m_lower + 2 * m_upper))^kappa
// between upper and lower layer midpoints (Vallis 2017 Section 3.3; Pierrehumbert 2010 Ch. 2).
float computeAtmosphereExnerPressureRatioGpu(
    float lowerLayerMassKilogramsPerSquareMeter,
    float upperLayerMassKilogramsPerSquareMeter,
    float poissonExponent
) {
    if (lowerLayerMassKilogramsPerSquareMeter <= 0.0 ||
        upperLayerMassKilogramsPerSquareMeter <= 0.0 ||
        poissonExponent <= 0.0) {
        return 1.0;
    }
    const float pressureRatio =
        upperLayerMassKilogramsPerSquareMeter /
        (lowerLayerMassKilogramsPerSquareMeter + 2.0 * upperLayerMassKilogramsPerSquareMeter);
    return pow(clamp(pressureRatio, 1.0e-7, 1.0), poissonExponent);
}

// Continuous dry convective conductance k_conv [W/(m^2*K)] such that F_conv = k_conv * max(Pi * T_1 - T_2, 0)
// relaxes (Pi * T_1 - T_2) on convectiveAdjustmentTimescaleSeconds while preserving FP32 conditioning.
float computeDryConvectiveConductanceGpu(
    float lowerLayerMassKilogramsPerSquareMeter,
    float upperLayerMassKilogramsPerSquareMeter,
    float specificHeatCapacityJoulesPerKilogramKelvin,
    float exnerPressureRatio,
    float convectiveAdjustmentTimescaleSeconds,
    float referenceConductanceScaleWattsPerSquareMeterKelvin,
    float substepDeltaSeconds
) {
    if (lowerLayerMassKilogramsPerSquareMeter <= 0.0 ||
        upperLayerMassKilogramsPerSquareMeter <= 0.0 ||
        specificHeatCapacityJoulesPerKilogramKelvin <= 0.0) {
        return 0.0;
    }
    const float weightedMassDenominator =
        lowerLayerMassKilogramsPerSquareMeter + upperLayerMassKilogramsPerSquareMeter * exnerPressureRatio;
    const float equilibriumCapacityFactor =
        specificHeatCapacityJoulesPerKilogramKelvin *
        (lowerLayerMassKilogramsPerSquareMeter * upperLayerMassKilogramsPerSquareMeter) /
        max(weightedMassDenominator, 1.0e-12);
    const float maximumConditionedConductance =
        3000.0 * max(
            referenceConductanceScaleWattsPerSquareMeterKelvin,
            equilibriumCapacityFactor / max(substepDeltaSeconds, 1.0e-3)
        );
    if (convectiveAdjustmentTimescaleSeconds <= 0.0) {
        return maximumConditionedConductance;
    }
    return min(equilibriumCapacityFactor / convectiveAdjustmentTimescaleSeconds, maximumConditionedConductance);
}

// Conservative one-sided dry adiabatic convective adjustment (Pierrehumbert 2010 Ch. 4):
// transfers enthalpy strictly lower -> upper when Pi_21 * T_lower > T_upper with exact deltaE_lower == -deltaE_upper.
void applyClosedFormDryConvectiveAdjustmentGpu(
    float lowerLayerMassKilogramsPerSquareMeter,
    float upperLayerMassKilogramsPerSquareMeter,
    float specificHeatCapacityJoulesPerKilogramKelvin,
    float exnerPressureRatio,
    float convectiveAdjustmentTimescaleSeconds,
    float minimumLowerLayerEnthalpy,
    float maximumUpperLayerEnthalpy,
    float deltaSeconds,
    inout float lowerLayerEnthalpyHigh,
    inout float lowerLayerEnthalpyLow,
    inout float upperLayerEnthalpyHigh,
    inout float upperLayerEnthalpyLow
) {
    if (deltaSeconds <= 0.0 ||
        lowerLayerMassKilogramsPerSquareMeter <= 0.0 ||
        upperLayerMassKilogramsPerSquareMeter <= 0.0 ||
        specificHeatCapacityJoulesPerKilogramKelvin <= 0.0) {
        return;
    }
    const float lowerLayerHeatCapacity =
        lowerLayerMassKilogramsPerSquareMeter * specificHeatCapacityJoulesPerKilogramKelvin;
    const float upperLayerHeatCapacity =
        upperLayerMassKilogramsPerSquareMeter * specificHeatCapacityJoulesPerKilogramKelvin;
    const float lowerLayerTemperature = (lowerLayerEnthalpyHigh + lowerLayerEnthalpyLow) / lowerLayerHeatCapacity;
    const float upperLayerTemperature = (upperLayerEnthalpyHigh + upperLayerEnthalpyLow) / upperLayerHeatCapacity;
    const float temperatureExcessKelvin = exnerPressureRatio * lowerLayerTemperature - upperLayerTemperature;
    if (temperatureExcessKelvin <= 0.0) {
        return;
    }

    const float weightedMassDenominator =
        lowerLayerMassKilogramsPerSquareMeter + upperLayerMassKilogramsPerSquareMeter * exnerPressureRatio;
    const float equilibriumEnergyTransferJoules =
        specificHeatCapacityJoulesPerKilogramKelvin *
        (lowerLayerMassKilogramsPerSquareMeter * upperLayerMassKilogramsPerSquareMeter * temperatureExcessKelvin) /
        weightedMassDenominator;
    const float relaxationFraction = (convectiveAdjustmentTimescaleSeconds <= 0.0)
        ? 1.0
        : computeOneMinusExpMinusXGpu(deltaSeconds / convectiveAdjustmentTimescaleSeconds);
    const float maximumLowerDropJoules = max(0.0, (lowerLayerEnthalpyHigh - minimumLowerLayerEnthalpy) + lowerLayerEnthalpyLow);
    const float maximumUpperGainJoules = max(0.0, (maximumUpperLayerEnthalpy - upperLayerEnthalpyHigh) - upperLayerEnthalpyLow);
    const float appliedEnergyTransferJoules = clamp(
        relaxationFraction * equilibriumEnergyTransferJoules,
        0.0,
        min(maximumLowerDropJoules, maximumUpperGainJoules)
    );
    if (appliedEnergyTransferJoules <= 0.0) {
        return;
    }
    addDoubleSingleFastMathSafe(lowerLayerEnthalpyHigh, lowerLayerEnthalpyLow, -appliedEnergyTransferJoules);
    addDoubleSingleFastMathSafe(upperLayerEnthalpyHigh, upperLayerEnthalpyLow, appliedEnergyTransferJoules);
}
