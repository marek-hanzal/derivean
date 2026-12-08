#pragma once

#include "simulation/radiation/RadiativeAntiderivatives.slang"

// Exact transit time from initialTemperatureKelvin to targetTemperatureKelvin under dT/dt = -k*(T^4 - T_eq^4)
// across both T_eq == 0 and T_eq > 0 (#133).
float computeTimeToReachRadiativeTemperatureGpu(
    float initialTemperatureKelvin,
    float targetTemperatureKelvin,
    float equilibriumTemperatureKelvin,
    float coolingRateCoefficient
) {
    if (coolingRateCoefficient <= 0.0) {
        return 1.0e38;
    }
    const float clampedEquilibriumTemperatureKelvin = max(equilibriumTemperatureKelvin, 0.0);
    const bool validCooling =
        (initialTemperatureKelvin > targetTemperatureKelvin &&
         targetTemperatureKelvin > clampedEquilibriumTemperatureKelvin);
    const bool validWarming =
        (initialTemperatureKelvin < targetTemperatureKelvin &&
         targetTemperatureKelvin < clampedEquilibriumTemperatureKelvin);
    if (!validCooling && !validWarming) {
        return 1.0e38;
    }
    if (validCooling && clampedEquilibriumTemperatureKelvin <= 1.0e-2 * targetTemperatureKelvin) {
        const float inverseInitialTemperature = 1.0 / initialTemperatureKelvin;
        const float inverseTargetTemperature = 1.0 / targetTemperatureKelvin;
        const float inverseTemperatureDifference =
            ((initialTemperatureKelvin - targetTemperatureKelvin) * inverseInitialTemperature) *
            inverseTargetTemperature;
        const float inverseTemperatureQuadratic =
            inverseTargetTemperature * inverseTargetTemperature +
            inverseInitialTemperature * inverseTargetTemperature +
            inverseInitialTemperature * inverseInitialTemperature;
        return max(0.0, (inverseTemperatureDifference * inverseTemperatureQuadratic) / (3.0 * coolingRateCoefficient));
    }
    const float initialNormalizedDeviation =
        (initialTemperatureKelvin - clampedEquilibriumTemperatureKelvin) / clampedEquilibriumTemperatureKelvin;
    const float targetNormalizedDeviation =
        (targetTemperatureKelvin - clampedEquilibriumTemperatureKelvin) / clampedEquilibriumTemperatureKelvin;
    const float characteristicRatePerSecond =
        (coolingRateCoefficient * clampedEquilibriumTemperatureKelvin) *
        (clampedEquilibriumTemperatureKelvin * clampedEquilibriumTemperatureKelvin);
    if (abs(initialNormalizedDeviation) <= 1.0e-3 && abs(targetNormalizedDeviation) <= 1.0e-3) {
        const float bernoulliRatio =
            (initialNormalizedDeviation * (1.0 + 1.5 * targetNormalizedDeviation)) /
            (targetNormalizedDeviation * (1.0 + 1.5 * initialNormalizedDeviation));
        const float bernoulliDimensionlessTime = 0.25 * log(max(bernoulliRatio, 1.0));
        return (bernoulliDimensionlessTime > 0.0) ? (bernoulliDimensionlessTime / characteristicRatePerSecond) : 1.0e38;
    }
    const float initialNormalizedDistance = abs(initialNormalizedDeviation);
    const float targetNormalizedDistance = abs(targetNormalizedDeviation);
    const float antiderivativeDifference = validCooling
        ? (evaluateCoolingRadiativeAntiderivativeGpu(targetNormalizedDistance) -
           evaluateCoolingRadiativeAntiderivativeGpu(initialNormalizedDistance))
        : (evaluateWarmingRadiativeAntiderivativeGpu(targetNormalizedDistance) -
           evaluateWarmingRadiativeAntiderivativeGpu(initialNormalizedDistance));
    return (antiderivativeDifference > 0.0) ? (antiderivativeDifference / characteristicRatePerSecond) : 1.0e38;
}
