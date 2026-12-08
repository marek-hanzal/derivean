#pragma once

#include "simulation/DoubleSingleCommon.slang"
#include "simulation/interior/GeothermalDirectionalExchange.slang"
#include "simulation/material/GpuMaterialParameters.slang"
#include "simulation/material/PhaseEquilibrium.slang"

// A positive mantle source can reverse a cooling trajectory at most once. Use the same
// piecewise solver before and after the reversal, starting at the actual turnaround enthalpy.
float computePiecewiseGeothermalExchangeJoulesPerSquareMeterGpu(
    GpuMaterialParameters thermodynamicMaterial,
    float surfaceDepthMeters,
    float inverseVolumetricHeatCapacity,
    float surfaceEnthalpyHigh,
    float surfaceEnthalpyLow,
    float mantleArealHeatCapacityJoulesPerSquareMeterKelvin,
    float initialTemperatureContrastKelvin,
    float conductanceWattsPerSquareMeterKelvin,
    float deltaSeconds,
    float radiogenicDeltaKelvin
) {
    if (conductanceWattsPerSquareMeterKelvin <= 0.0 ||
        (initialTemperatureContrastKelvin == 0.0 && radiogenicDeltaKelvin <= 0.0)) {
        return 0.0;
    }
    const float sourceKelvinPerSecond = radiogenicDeltaKelvin / deltaSeconds;
    float remainingSeconds = deltaSeconds;
    float contrastMagnitudeKelvin = abs(initialTemperatureContrastKelvin);
    bool isHeatingDirection = initialTemperatureContrastKelvin >= 0.0;
    float totalExchange = 0.0;
    [loop]
    for (int directionIndex = 0; directionIndex < 2; ++directionIndex) {
        const float directionalExchange = advanceDirectionalGeothermalExchangeJoulesPerSquareMeterGpu(
            thermodynamicMaterial, surfaceDepthMeters, inverseVolumetricHeatCapacity,
            surfaceEnthalpyHigh, surfaceEnthalpyLow, mantleArealHeatCapacityJoulesPerSquareMeterKelvin,
            contrastMagnitudeKelvin, isHeatingDirection,
            isHeatingDirection ? sourceKelvinPerSecond : -sourceKelvinPerSecond,
            conductanceWattsPerSquareMeterKelvin, remainingSeconds
        );
        totalExchange += directionalExchange;
        if (isHeatingDirection || remainingSeconds <= 0.0 || sourceKelvinPerSecond <= 0.0) {
            break;
        }
        addDoubleSingleFastMathSafe(surfaceEnthalpyHigh, surfaceEnthalpyLow, directionalExchange * inverseVolumetricHeatCapacity);
        contrastMagnitudeKelvin = 0.0;
        isHeatingDirection = true;
    }
    return totalExchange;
}

// Resolve an active mantle floor chronologically. Short substeps keep a floor that is reached and
// released within the same macro step from being hidden by a final-state donor limit.
float computeFloorLimitedGeothermalExchangeJoulesPerSquareMeterGpu(
    GpuMaterialParameters thermodynamicMaterial,
    uint thermodynamicMaterialIndex,
    float surfaceDepthMeters,
    float inverseVolumetricHeatCapacity,
    float surfaceEnthalpyHigh,
    float surfaceEnthalpyLow,
    float minimumSurfaceEnthalpy,
    float maximumSurfaceEnthalpy,
    float mantleArealHeatCapacity,
    float minimumMantleTemperatureKelvin,
    float initialHeadroomKelvin,
    float conductance,
    float deltaSeconds,
    float radiogenicDeltaKelvin
) {
    // Refine only when the minimum could limit the transfer. Each interval can spend only heat
    // produced by the end of that interval, reserving any dose needed to reach the mantle floor.
    const int substepCount = 128;
    const float substepSeconds = deltaSeconds / float(substepCount);
    const float substepRadiogenicDeltaKelvin = radiogenicDeltaKelvin / float(substepCount);
    float headroomKelvin = initialHeadroomKelvin;
    float totalExchangeHigh = 0.0;
    float totalExchangeLow = 0.0;

    [loop]
    for (int substepIndex = 0; substepIndex < substepCount; ++substepIndex) {
        const float specificEnthalpy = (surfaceEnthalpyHigh + surfaceEnthalpyLow) / surfaceDepthMeters;
        float surfaceTemperatureKelvin = specificEnthalpy;
        float solidFraction = 0.0;
        uint surfaceMaterialIndex = thermodynamicMaterialIndex;
        bool isLocked = false;
        equilibratePhaseFromEnthalpy(
            specificEnthalpy, thermodynamicMaterial, thermodynamicMaterialIndex,
            surfaceTemperatureKelvin, solidFraction, surfaceMaterialIndex, isLocked
        );
        const float contrastKelvin = (minimumMantleTemperatureKelvin - surfaceTemperatureKelvin) + max(0.0, headroomKelvin);
        const float usableSourceKelvin = max(0.0, substepRadiogenicDeltaKelvin - max(0.0, -headroomKelvin));
        const float exchangeSeconds = headroomKelvin < 0.0 && contrastKelvin >= 0.0
            ? substepSeconds * (usableSourceKelvin / substepRadiogenicDeltaKelvin)
            : substepSeconds;
        const float requestedExchange = exchangeSeconds > 0.0
            ? computePiecewiseGeothermalExchangeJoulesPerSquareMeterGpu(
                thermodynamicMaterial, surfaceDepthMeters, inverseVolumetricHeatCapacity,
                surfaceEnthalpyHigh, surfaceEnthalpyLow, mantleArealHeatCapacity,
                contrastKelvin, conductance, exchangeSeconds, usableSourceKelvin
            )
            : 0.0;
        headroomKelvin += substepRadiogenicDeltaKelvin;
        const float maximumMantleLoss = max(0.0, headroomKelvin) * mantleArealHeatCapacity;
        const float maximumSurfaceGain =
            max(0.0, (maximumSurfaceEnthalpy - surfaceEnthalpyHigh) - surfaceEnthalpyLow) / inverseVolumetricHeatCapacity;
        const float maximumSurfaceLoss =
            max(0.0, (surfaceEnthalpyHigh - minimumSurfaceEnthalpy) + surfaceEnthalpyLow) / inverseVolumetricHeatCapacity;
        const float exchange = clamp(requestedExchange, -maximumSurfaceLoss, min(maximumSurfaceGain, maximumMantleLoss));
        addDoubleSingleFastMathSafe(surfaceEnthalpyHigh, surfaceEnthalpyLow, exchange * inverseVolumetricHeatCapacity);
        addDoubleSingleFastMathSafe(totalExchangeHigh, totalExchangeLow, exchange);
        headroomKelvin -= exchange / mantleArealHeatCapacity;
    }
    return totalExchangeHigh + totalExchangeLow;
}
