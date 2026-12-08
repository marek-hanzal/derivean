#pragma once

#include "simulation/interior/GeothermalPhaseExchange.slang"
#include "simulation/material/GpuMaterialParameters.slang"
#include "simulation/material/SpecificEnthalpy.slang"

float computeReducedTwoReservoirHeatCapacityGpu(
    float surfaceArealHeatCapacityJoulesPerSquareMeterKelvin,
    float mantleArealHeatCapacityJoulesPerSquareMeterKelvin
) {
    if (surfaceArealHeatCapacityJoulesPerSquareMeterKelvin <= 0.0 ||
        mantleArealHeatCapacityJoulesPerSquareMeterKelvin <= 0.0) {
        return 0.0;
    }
    return surfaceArealHeatCapacityJoulesPerSquareMeterKelvin /
        (1.0 + surfaceArealHeatCapacityJoulesPerSquareMeterKelvin / mantleArealHeatCapacityJoulesPerSquareMeterKelvin);
}

// Traverse up to three consecutive enthalpy regimes in one direction (Voller, Cross & Markatos 1987).
// A radiogenic source can stop a cooling leg at thermal balance before the heating leg begins.
float advanceDirectionalGeothermalExchangeJoulesPerSquareMeterGpu(
    GpuMaterialParameters thermodynamicMaterial,
    float surfaceDepthMeters,
    float inverseVolumetricHeatCapacity,
    float surfaceEnthalpyHigh,
    float surfaceEnthalpyLow,
    float mantleArealHeatCapacityJoulesPerSquareMeterKelvin,
    float initialTemperatureContrastMagnitudeKelvin,
    bool isHeatingDirection,
    float signedSourceKelvinPerSecond,
    float conductanceWattsPerSquareMeterKelvin,
    inout float remainingSeconds
) {
    const float surfaceReferenceArealHeatCapacity = surfaceDepthMeters / inverseVolumetricHeatCapacity;
    const float liquidReducedHeatCapacity = computeReducedTwoReservoirHeatCapacityGpu(
        surfaceReferenceArealHeatCapacity,
        mantleArealHeatCapacityJoulesPerSquareMeterKelvin
    );

    const float latentTemperatureEquivalentKelvin =
        computeLatentTemperatureEquivalentKelvin(thermodynamicMaterial);
    const bool hasPhaseTransition = (latentTemperatureEquivalentKelvin > 0.0);

    float firstStageReducedHeatCapacity = liquidReducedHeatCapacity;
    float secondStageReducedHeatCapacity = liquidReducedHeatCapacity;
    float thirdStageReducedHeatCapacity = liquidReducedHeatCapacity;
    bool firstStageHasPhaseBoundary = false;
    bool firstStageActive = true;
    bool secondStageActive = false;
    float firstStageBoundaryEnergyJoulesPerSquareMeter = 0.0;
    float secondStageBoundaryEnergyJoulesPerSquareMeter = 0.0;

    if (hasPhaseTransition) {
        const float solidHeatCapacityRatio = computeSolidSpecificHeatCapacityRatio(thermodynamicMaterial);
        const float solidusTemperatureKelvin = thermodynamicMaterial.densityAndThermodynamics.z;
        const float liquidusTemperatureKelvin =
            max(thermodynamicMaterial.densityAndThermodynamics.w, solidusTemperatureKelvin);
        const float meltingIntervalKelvin = liquidusTemperatureKelvin - solidusTemperatureKelvin;
        const bool isIsothermalPhaseTransition = (meltingIntervalKelvin <= 1.0e-4);

        const float solidusSpecificEnthalpy = solidHeatCapacityRatio * solidusTemperatureKelvin;
        const float liquidusSpecificEnthalpy =
            computeLiquidusSpecificEnthalpyEquivalentKelvin(thermodynamicMaterial);
        const float solidusDepthEnthalpy = surfaceDepthMeters * solidusSpecificEnthalpy;
        const float liquidusDepthEnthalpy = surfaceDepthMeters * liquidusSpecificEnthalpy;
        const float totalMushEnergyJoulesPerSquareMeter =
            max(0.0, liquidusDepthEnthalpy - solidusDepthEnthalpy) / inverseVolumetricHeatCapacity;

        const float solidReducedHeatCapacity = computeReducedTwoReservoirHeatCapacityGpu(
            surfaceReferenceArealHeatCapacity * solidHeatCapacityRatio,
            mantleArealHeatCapacityJoulesPerSquareMeterKelvin
        );

        // On an isothermal plateau (T_solidus == T_liquidus), surface temperature stays constant while latent heat
        // changes (C_surface -> infinity), so mantle relaxes exponentially with C_mantle alone.
        // On a finite-width melting interval (T_solidus < T_liquidus), effective surface heat capacity in the mush
        // is C_surface,ref * (enthalpy_liquidus - enthalpy_solidus) / (T_liquidus - T_solidus).
        float mushReducedHeatCapacity = mantleArealHeatCapacityJoulesPerSquareMeterKelvin;
        if (!isIsothermalPhaseTransition) {
            const float mushEffectiveHeatCapacityRatio =
                max(liquidusSpecificEnthalpy - solidusSpecificEnthalpy, 0.0) / meltingIntervalKelvin;
            mushReducedHeatCapacity = computeReducedTwoReservoirHeatCapacityGpu(
                surfaceReferenceArealHeatCapacity * mushEffectiveHeatCapacityRatio,
                mantleArealHeatCapacityJoulesPerSquareMeterKelvin
            );
        }

        const float depthEnthalpyBelowSolidus =
            (solidusDepthEnthalpy - surfaceEnthalpyHigh) - surfaceEnthalpyLow;
        const float depthEnthalpyAboveLiquidus =
            (surfaceEnthalpyHigh - liquidusDepthEnthalpy) + surfaceEnthalpyLow;

        // Heating traverses Solid -> Mush/Isothermal -> Liquid; cooling traverses Liquid -> Mush/Isothermal -> Solid.
        const float firstBoundaryDepthEnthalpy =
            isHeatingDirection ? depthEnthalpyBelowSolidus : depthEnthalpyAboveLiquidus;
        const float secondBoundaryDepthEnthalpy =
            isHeatingDirection ? (-depthEnthalpyAboveLiquidus) : (-depthEnthalpyBelowSolidus);

        firstStageReducedHeatCapacity = isHeatingDirection ? solidReducedHeatCapacity : liquidReducedHeatCapacity;
        secondStageReducedHeatCapacity = mushReducedHeatCapacity;
        thirdStageReducedHeatCapacity = isHeatingDirection ? liquidReducedHeatCapacity : solidReducedHeatCapacity;
        firstStageHasPhaseBoundary = true;
        firstStageActive = (firstBoundaryDepthEnthalpy > 0.0);
        secondStageActive = (secondBoundaryDepthEnthalpy > 0.0);
        firstStageBoundaryEnergyJoulesPerSquareMeter =
            firstStageActive ? (firstBoundaryDepthEnthalpy / inverseVolumetricHeatCapacity) : 0.0;
        secondStageBoundaryEnergyJoulesPerSquareMeter = secondStageActive
            ? (firstStageActive
                   ? totalMushEnergyJoulesPerSquareMeter
                   : (secondBoundaryDepthEnthalpy / inverseVolumetricHeatCapacity))
            : 0.0;
    }

    float remainingContrastMagnitudeKelvin = initialTemperatureContrastMagnitudeKelvin;
    float accumulatedEnergyMagnitudeJoulesPerSquareMeter = 0.0;

    for (int regimeStageIndex = 0; regimeStageIndex < 3; ++regimeStageIndex) {
        if (remainingSeconds <= 0.0 ||
            (remainingContrastMagnitudeKelvin <= 0.0 && signedSourceKelvinPerSecond <= 0.0)) {
            break;
        }
        bool stageActive = true;
        bool stageHasPhaseBoundary = false;
        float stageReducedHeatCapacity = thirdStageReducedHeatCapacity;
        float stageBoundaryEnergyJoulesPerSquareMeter = 0.0;
        if (regimeStageIndex == 0) {
            stageActive = firstStageActive;
            stageHasPhaseBoundary = firstStageHasPhaseBoundary;
            stageReducedHeatCapacity = firstStageReducedHeatCapacity;
            stageBoundaryEnergyJoulesPerSquareMeter = firstStageBoundaryEnergyJoulesPerSquareMeter;
        } else if (regimeStageIndex == 1) {
            stageActive = secondStageActive;
            stageHasPhaseBoundary = true;
            stageReducedHeatCapacity = secondStageReducedHeatCapacity;
            stageBoundaryEnergyJoulesPerSquareMeter = secondStageBoundaryEnergyJoulesPerSquareMeter;
        }
        if (!stageActive) {
            continue;
        }
        advanceGeothermalExchangeRegimeGpu(
            conductanceWattsPerSquareMeterKelvin,
            stageReducedHeatCapacity,
            stageHasPhaseBoundary,
            stageBoundaryEnergyJoulesPerSquareMeter,
            signedSourceKelvinPerSecond,
            remainingSeconds,
            remainingContrastMagnitudeKelvin,
            accumulatedEnergyMagnitudeJoulesPerSquareMeter
        );
    }

    return isHeatingDirection
        ? accumulatedEnergyMagnitudeJoulesPerSquareMeter
        : -accumulatedEnergyMagnitudeJoulesPerSquareMeter;
}
