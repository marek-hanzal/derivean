#pragma once

#include "simulation/radiation/RadiativeAntiderivatives.slang"

// Transit time from initialTemperatureKelvin to targetTemperatureKelvin under dT/dt = -k*(T^4 - T_eq^4)
// across both T_eq == 0 and T_eq > 0 (#133).
float computeTimeToReachRadiativeTemperatureGpu(
    float initialTemperatureKelvin,
    float targetTemperatureKelvin,
    float equilibriumTemperatureKelvin,
    float coolingRateCoefficient
) {
    // A one-ULP enthalpy difference can already round to the boundary temperature.
    if (initialTemperatureKelvin == targetTemperatureKelvin) {
        return 0.0;
    }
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
    float dimensionlessTransitTime;
    if (abs(initialNormalizedDeviation) <= 1.0e-3 && abs(targetNormalizedDeviation) <= 1.0e-3) {
        const float bernoulliRatio =
            (initialNormalizedDeviation * (1.0 + 1.5 * targetNormalizedDeviation)) /
            (targetNormalizedDeviation * (1.0 + 1.5 * initialNormalizedDeviation));
        dimensionlessTransitTime = 0.25 * log(max(bernoulliRatio, 1.0));
    } else {
        const float initialNormalizedDistance = abs(initialNormalizedDeviation);
        const float targetNormalizedDistance = abs(targetNormalizedDeviation);
        dimensionlessTransitTime = validCooling
            ? (evaluateCoolingRadiativeAntiderivativeGpu(targetNormalizedDistance) -
               evaluateCoolingRadiativeAntiderivativeGpu(initialNormalizedDistance))
            : (evaluateWarmingRadiativeAntiderivativeGpu(targetNormalizedDistance) -
               evaluateWarmingRadiativeAntiderivativeGpu(initialNormalizedDistance));
    }
    if (dimensionlessTransitTime > 0.0) {
        return dimensionlessTransitTime / characteristicRatePerSecond;
    }

    // A reachable boundary can have a sub-resolution antiderivative difference. Integrate over the
    // short temperature span with the factored Stefan-Boltzmann rate at its midpoint (docs/credits.md).
    const float temperatureSpanKelvin = targetTemperatureKelvin - initialTemperatureKelvin;
    const float midpointTemperatureKelvin = initialTemperatureKelvin + 0.5 * temperatureSpanKelvin;
    const float midpointDeviationKelvin = 0.5 *
        ((initialTemperatureKelvin - clampedEquilibriumTemperatureKelvin) +
         (targetTemperatureKelvin - clampedEquilibriumTemperatureKelvin));
    const float midpointFourthPowerDifference = abs(midpointDeviationKelvin) *
        (midpointTemperatureKelvin + clampedEquilibriumTemperatureKelvin) *
        (midpointTemperatureKelvin * midpointTemperatureKelvin +
         clampedEquilibriumTemperatureKelvin * clampedEquilibriumTemperatureKelvin);
    return (abs(temperatureSpanKelvin) / midpointFourthPowerDifference) / coolingRateCoefficient;
}
