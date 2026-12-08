#pragma once

#include "simulation/interior/StableExponentialAndLogarithm.slang"

// Integrates the surface flux for a constant source in one enthalpy regime. With reduced
// capacity C and conductance G, the contrast obeys D' = source - (G / C) * D.
float computeForcedGeothermalExchangeJoulesPerSquareMeterGpu(
    float reducedHeatCapacity,
    float contrastKelvin,
    float signedSourceKelvinPerSecond,
    float durationSeconds,
    float relaxationArgument,
    float relaxedFraction
) {
    // 1 - (1 - exp(-x)) / x, evaluated without cancellation for small x.
    const float sourceTransferFraction = relaxationArgument < 0.125
        ? relaxationArgument * (0.5 - relaxationArgument *
            ((1.0 / 6.0) - relaxationArgument * ((1.0 / 24.0) - relaxationArgument * (1.0 / 120.0))))
        : 1.0 - relaxedFraction / relaxationArgument;
    return reducedHeatCapacity *
        (contrastKelvin * relaxedFraction + signedSourceKelvinPerSecond * durationSeconds * sourceTransferFraction);
}

// Advance to the first of a phase boundary, a cooling-to-heating reversal, or the end of the interval.
void advanceGeothermalExchangeRegimeGpu(
    float conductanceWattsPerSquareMeterKelvin,
    float reducedHeatCapacityJoulesPerSquareMeterKelvin,
    bool hasPhaseBoundary,
    float boundaryEnergyMagnitudeJoulesPerSquareMeter,
    float signedSourceKelvinPerSecond,
    inout float remainingSeconds,
    inout float remainingTemperatureContrastMagnitudeKelvin,
    inout float accumulatedEnergyMagnitudeJoulesPerSquareMeter
) {
    if (reducedHeatCapacityJoulesPerSquareMeterKelvin <= 0.0 ||
        (hasPhaseBoundary && boundaryEnergyMagnitudeJoulesPerSquareMeter <= 0.0)) {
        return;
    }

    const float relaxationRate = conductanceWattsPerSquareMeterKelvin / reducedHeatCapacityJoulesPerSquareMeterKelvin;
    const float initialContrastKelvin = remainingTemperatureContrastMagnitudeKelvin;
    float stageSeconds = remainingSeconds;
    bool reversesDirection = false;
    if (signedSourceKelvinPerSecond < 0.0) {
        const float reversalRatio = initialContrastKelvin * relaxationRate / -signedSourceKelvinPerSecond;
        const float reversalArgument = reversalRatio < 0.0625
            ? computeNegativeLogarithmOneMinusFractionGpu(reversalRatio / (1.0 + reversalRatio))
            : log(1.0 + reversalRatio);
        const float reversalSeconds = reversalArgument / relaxationRate;
        reversesDirection = reversalSeconds < stageSeconds;
        stageSeconds = min(stageSeconds, reversalSeconds);
    }
    const float relaxationArgument = relaxationRate * stageSeconds;
    const float relaxedFraction = computeOneMinusExpMinusXGpu(relaxationArgument);
    const float initialAsymptoticEnergy = reducedHeatCapacityJoulesPerSquareMeterKelvin * initialContrastKelvin;
    const float stageEnergy = signedSourceKelvinPerSecond == 0.0
        ? initialAsymptoticEnergy * relaxedFraction
        : computeForcedGeothermalExchangeJoulesPerSquareMeterGpu(
            reducedHeatCapacityJoulesPerSquareMeterKelvin, initialContrastKelvin,
            signedSourceKelvinPerSecond, stageSeconds, relaxationArgument, relaxedFraction
        );

    if (hasPhaseBoundary && stageEnergy > boundaryEnergyMagnitudeJoulesPerSquareMeter) {
        float crossingSeconds;
        float crossingContrastKelvin;
        if (signedSourceKelvinPerSecond == 0.0) {
            const float boundaryFraction = boundaryEnergyMagnitudeJoulesPerSquareMeter / initialAsymptoticEnergy;
            crossingSeconds =
                (reducedHeatCapacityJoulesPerSquareMeterKelvin / conductanceWattsPerSquareMeterKelvin) *
                computeNegativeLogarithmOneMinusFractionGpu(boundaryFraction);
            crossingContrastKelvin = initialContrastKelvin * (1.0 - boundaryFraction);
        } else {
            // Flux has one sign before a reversal. Bracket the phase crossing inside that monotone segment.
            const float boundaryFraction = boundaryEnergyMagnitudeJoulesPerSquareMeter / stageEnergy;
            float upperSeconds = stageSeconds * (signedSourceKelvinPerSecond > 0.0
                ? sqrt(boundaryFraction) : boundaryFraction);
            if (signedSourceKelvinPerSecond > 0.0 && boundaryEnergyMagnitudeJoulesPerSquareMeter < initialAsymptoticEnergy) {
                const float sourceFreeBoundaryFraction = boundaryEnergyMagnitudeJoulesPerSquareMeter / initialAsymptoticEnergy;
                upperSeconds = min(upperSeconds,
                    computeNegativeLogarithmOneMinusFractionGpu(sourceFreeBoundaryFraction) / relaxationRate);
            }
            float lowerSeconds = 0.0;
            [loop]
            for (int iteration = 0; iteration < 22; ++iteration) {
                const float midpointSeconds = 0.5 * (lowerSeconds + upperSeconds);
                const float midpointArgument = relaxationRate * midpointSeconds;
                const float midpointEnergy = computeForcedGeothermalExchangeJoulesPerSquareMeterGpu(
                    reducedHeatCapacityJoulesPerSquareMeterKelvin, initialContrastKelvin, signedSourceKelvinPerSecond,
                    midpointSeconds, midpointArgument, computeOneMinusExpMinusXGpu(midpointArgument)
                );
                if (midpointEnergy < boundaryEnergyMagnitudeJoulesPerSquareMeter) {
                    lowerSeconds = midpointSeconds;
                } else {
                    upperSeconds = midpointSeconds;
                }
            }
            crossingSeconds = 0.5 * (lowerSeconds + upperSeconds);
            crossingContrastKelvin = initialContrastKelvin + signedSourceKelvinPerSecond * crossingSeconds -
                boundaryEnergyMagnitudeJoulesPerSquareMeter / reducedHeatCapacityJoulesPerSquareMeterKelvin;
        }
        remainingSeconds = max(0.0, remainingSeconds - crossingSeconds);
        remainingTemperatureContrastMagnitudeKelvin = max(0.0, crossingContrastKelvin);
        accumulatedEnergyMagnitudeJoulesPerSquareMeter += boundaryEnergyMagnitudeJoulesPerSquareMeter;
        return;
    }

    accumulatedEnergyMagnitudeJoulesPerSquareMeter += max(0.0, stageEnergy);
    remainingTemperatureContrastMagnitudeKelvin = 0.0;
    remainingSeconds = reversesDirection ? max(0.0, remainingSeconds - stageSeconds) : 0.0;
}
