#pragma once

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-atmosphere/schema/PlanetAtmosphereState.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::simulation::columnAtmosphere {

struct GasColumnInventory {
    double massKilograms = 0.0;
    double moles = 0.0;
};

struct WaterVaporEquilibriumResult {
    double atmosphericWaterVaporMassKilograms = 0.0;
    double condensedSurfaceWaterMassKilograms = 0.0;
    double condensedWaterMassChangeKilograms = 0.0;
};

struct SilicateVaporEquilibriumResult {
    double targetSilicateVaporMassKilograms = 0.0;
    double requestedCrustBasaltMassDeltaKilograms = 0.0;
};

struct CoupledRadiativeVaporCeilingResult {
    double effectiveWaterVaporMassKilograms = 0.0;
    double effectiveSilicateVaporMassKilograms = 0.0;
};

[[nodiscard]] inline GasColumnInventory computeDryGasColumnInventory(double carbonDioxideMassKilograms,
                                                                     double nitrogenMassKilograms,
                                                                     double silicateVaporMassKilograms,
                                                                     double oxygenMassKilograms = 0.0) noexcept {
    return {
        .massKilograms =
            carbonDioxideMassKilograms + nitrogenMassKilograms + oxygenMassKilograms + silicateVaporMassKilograms,
        .moles = (carbonDioxideMassKilograms / carbonDioxideMolarMassKilogramsPerMole) +
                 (nitrogenMassKilograms / nitrogenMolarMassKilogramsPerMole) +
                 (oxygenMassKilograms / oxygenMolarMassKilogramsPerMole) +
                 (silicateVaporMassKilograms / silicateVaporMolarMassKilogramsPerMole),
    };
}

[[nodiscard]] inline GasColumnInventory computeNonSilicateGasColumnInventory(
    double waterVaporMassKilograms, double carbonDioxideMassKilograms, double nitrogenMassKilograms,
    double oxygenMassKilograms = 0.0) noexcept {
    return {
        .massKilograms =
            waterVaporMassKilograms + carbonDioxideMassKilograms + nitrogenMassKilograms + oxygenMassKilograms,
        .moles = (waterVaporMassKilograms / waterMolarMassKilogramsPerMole) +
                 (carbonDioxideMassKilograms / carbonDioxideMolarMassKilogramsPerMole) +
                 (nitrogenMassKilograms / nitrogenMolarMassKilogramsPerMole) +
                 (oxygenMassKilograms / oxygenMolarMassKilogramsPerMole),
    };
}

// Evaluates exact Dalton-saturated H2O vapor ceiling [kg] over a dry background gas column (+inf above T_c).
[[nodiscard]] inline double computeDaltonSaturatedWaterVaporLimitKilograms(
    const GasColumnInventory& dryGasInventory, double waterSaturationPressurePascals, double surfaceAreaSquareMeters,
    double surfaceGravityMetersPerSecondSquared) noexcept {
    if (!std::isfinite(waterSaturationPressurePascals)) {
        return std::numeric_limits<double>::infinity();
    }
    const double dryPressurePascals =
        dryGasInventory.massKilograms * (surfaceGravityMetersPerSecondSquared / std::max(surfaceAreaSquareMeters, 1.0));
    const double columnFactor =
        computeWaterVaporColumnCompressionFactor(dryPressurePascals, waterSaturationPressurePascals);
    return solveDaltonSaturatedWaterVaporMassKilograms(dryGasInventory.massKilograms, dryGasInventory.moles,
                                                       columnFactor * waterSaturationPressurePascals,
                                                       surfaceAreaSquareMeters, surfaceGravityMetersPerSecondSquared);
}

[[nodiscard]] inline double computeDaltonSaturatedWaterVaporLimitKilograms(
    double carbonDioxideMassKilograms, double nitrogenMassKilograms, double silicateVaporMassKilograms,
    double waterSaturationPressurePascals, double surfaceAreaSquareMeters, double surfaceGravityMetersPerSecondSquared,
    double oxygenMassKilograms = 0.0) noexcept {
    return computeDaltonSaturatedWaterVaporLimitKilograms(
        computeDryGasColumnInventory(carbonDioxideMassKilograms, nitrogenMassKilograms, silicateVaporMassKilograms,
                                     oxygenMassKilograms),
        waterSaturationPressurePascals, surfaceAreaSquareMeters, surfaceGravityMetersPerSecondSquared);
}

// Evaluates exact Dalton-saturated silicate rock-vapor mass [kg] over non-silicate background gases.
[[nodiscard]] inline double computeDaltonSaturatedSilicateVaporMassKilograms(
    double waterVaporMassKilograms, double carbonDioxideMassKilograms, double nitrogenMassKilograms,
    double silicateSaturationPressurePascals, double surfaceAreaSquareMeters,
    double surfaceGravityMetersPerSecondSquared, double oxygenMassKilograms = 0.0) noexcept {
    const GasColumnInventory nonSilicate = computeNonSilicateGasColumnInventory(
        waterVaporMassKilograms, carbonDioxideMassKilograms, nitrogenMassKilograms, oxygenMassKilograms);
    return solveDaltonSpeciesMassForPartialPressureKilograms(
        nonSilicate.massKilograms, nonSilicate.moles, silicateVaporMolarMassKilogramsPerMole,
        silicateSaturationPressurePascals, surfaceAreaSquareMeters, surfaceGravityMetersPerSecondSquared);
}

// Conservatively equilibrates atmospheric H2O vapor against condensed surface water using exact Dalton saturation.
[[nodiscard]] inline WaterVaporEquilibriumResult equilibrateDaltonWaterVaporPhase(
    double currentWaterVaporMassKilograms, double currentCondensedWaterMassKilograms,
    const GasColumnInventory& dryGasInventory, double waterSaturationPressurePascals, double surfaceAreaSquareMeters,
    double surfaceGravityMetersPerSecondSquared) noexcept {
    if (!std::isfinite(waterSaturationPressurePascals)) {
        return currentCondensedWaterMassKilograms > 0.0
                   ? WaterVaporEquilibriumResult{currentWaterVaporMassKilograms + currentCondensedWaterMassKilograms,
                                                 0.0, -currentCondensedWaterMassKilograms}
                   : WaterVaporEquilibriumResult{currentWaterVaporMassKilograms, currentCondensedWaterMassKilograms,
                                                 0.0};
    }
    const double targetMaximumVaporMass = computeDaltonSaturatedWaterVaporLimitKilograms(
        dryGasInventory, waterSaturationPressurePascals, surfaceAreaSquareMeters, surfaceGravityMetersPerSecondSquared);
    if (currentWaterVaporMassKilograms > targetMaximumVaporMass) {
        const double condensedMass = currentWaterVaporMassKilograms - targetMaximumVaporMass;
        return {targetMaximumVaporMass, currentCondensedWaterMassKilograms + condensedMass, condensedMass};
    }
    if (currentCondensedWaterMassKilograms > 0.0) {
        const double evaporatedMass =
            std::min(currentCondensedWaterMassKilograms, targetMaximumVaporMass - currentWaterVaporMassKilograms);
        return {currentWaterVaporMassKilograms + evaporatedMass, currentCondensedWaterMassKilograms - evaporatedMass,
                -evaporatedMass};
    }
    return {currentWaterVaporMassKilograms, currentCondensedWaterMassKilograms, 0.0};
}

// Evaluates Dalton silicate rock-vapor <-> basalt crust coexistence target and requested signed basalt mass delta
// (positive = silicate rain onto crust; negative = vaporization from crust above 2200 K).
[[nodiscard]] inline SilicateVaporEquilibriumResult computeDaltonSilicateVaporEquilibrium(
    double currentSilicateVaporMassKilograms, double availableCrustBasaltMassKilograms, double waterVaporMassKilograms,
    double carbonDioxideMassKilograms, double nitrogenMassKilograms, double temperatureKelvin,
    double surfaceAreaSquareMeters, double surfaceGravityMetersPerSecondSquared,
    double oxygenMassKilograms = 0.0) noexcept {
    const double silicateSaturationPressure = computeSilicateSaturationVaporPressurePascals(temperatureKelvin);
    const double desiredSilicateVaporMass = computeDaltonSaturatedSilicateVaporMassKilograms(
        waterVaporMassKilograms, carbonDioxideMassKilograms, nitrogenMassKilograms, silicateSaturationPressure,
        surfaceAreaSquareMeters, surfaceGravityMetersPerSecondSquared, oxygenMassKilograms);
    const double targetSilicateVaporMass =
        std::min(desiredSilicateVaporMass, maximumSilicateVaporCrustMassFraction *
                                               (availableCrustBasaltMassKilograms + currentSilicateVaporMassKilograms));
    if (currentSilicateVaporMassKilograms > targetSilicateVaporMass) {
        return {targetSilicateVaporMass, currentSilicateVaporMassKilograms - targetSilicateVaporMass};
    }
    if (targetSilicateVaporMass > currentSilicateVaporMassKilograms && temperatureKelvin > 2200.0 &&
        availableCrustBasaltMassKilograms > 0.0) {
        const double actualVaporized =
            std::min(targetSilicateVaporMass - currentSilicateVaporMassKilograms,
                     maximumSilicateVaporCrustMassFraction * availableCrustBasaltMassKilograms);
        return {currentSilicateVaporMassKilograms + actualVaporized, -actualVaporized};
    }
    return {currentSilicateVaporMassKilograms, 0.0};
}

// Equilibrates H2O and silicate vapor phases on a trial PlanetAtmosphereState without mutating column arrays.
// Places the combined post-equilibrium condensed H2O reserve (buffer + spatialSurfaceWaterMassKilograms) into
// trialAtmosphere.condensedSurfaceWaterMassKilograms so callers evaluate trial enthalpy with zero double-counting.
[[nodiscard]] inline double equilibrateTrialAtmosphereVaporPhases(
    PlanetAtmosphereState& trialAtmosphere, double availableCrustBasaltMassKilograms, double temperatureKelvin,
    double surfaceAreaSquareMeters, double surfaceGravityMetersPerSecondSquared,
    double spatialSurfaceWaterMassKilograms = 0.0) noexcept {
    const GasColumnInventory dryGasInventory = computeDryGasColumnInventory(
        trialAtmosphere.atmosphericCarbonDioxideMassKilograms, trialAtmosphere.atmosphericNitrogenMassKilograms,
        trialAtmosphere.atmosphericSilicateVaporMassKilograms, trialAtmosphere.atmosphericOxygenMassKilograms);
    const double totalInitialCondensedWater = std::max(0.0, trialAtmosphere.condensedSurfaceWaterMassKilograms) +
                                              std::max(0.0, spatialSurfaceWaterMassKilograms);
    const WaterVaporEquilibriumResult waterEquilibrium =
        equilibrateDaltonWaterVaporPhase(trialAtmosphere.atmosphericWaterVaporMassKilograms, totalInitialCondensedWater,
                                         dryGasInventory, computeWaterSaturationVaporPressurePascals(temperatureKelvin),
                                         surfaceAreaSquareMeters, surfaceGravityMetersPerSecondSquared);
    trialAtmosphere.atmosphericWaterVaporMassKilograms = waterEquilibrium.atmosphericWaterVaporMassKilograms;
    trialAtmosphere.condensedSurfaceWaterMassKilograms = waterEquilibrium.condensedSurfaceWaterMassKilograms;
    const SilicateVaporEquilibriumResult silicateEquilibrium = computeDaltonSilicateVaporEquilibrium(
        trialAtmosphere.atmosphericSilicateVaporMassKilograms, availableCrustBasaltMassKilograms,
        trialAtmosphere.atmosphericWaterVaporMassKilograms, trialAtmosphere.atmosphericCarbonDioxideMassKilograms,
        trialAtmosphere.atmosphericNitrogenMassKilograms, temperatureKelvin, surfaceAreaSquareMeters,
        surfaceGravityMetersPerSecondSquared, trialAtmosphere.atmosphericOxygenMassKilograms);
    trialAtmosphere.atmosphericSilicateVaporMassKilograms = silicateEquilibrium.targetSilicateVaporMassKilograms;
    return silicateEquilibrium.requestedCrustBasaltMassDeltaKilograms;
}

// Evaluates instantaneous coupled Dalton Clausius-Clapeyron vapor ceilings for radiative transfer (1 pass when no
// silicate vapor is active, 3 fixed-point passes when silicate rock vapor >= 1200 K is active).
[[nodiscard]] inline CoupledRadiativeVaporCeilingResult equilibrateRadiativeAtmosphericVaporPhases(
    const PlanetAtmosphereState& state, double temperatureKelvin, double surfaceAreaSquareMeters,
    double surfaceGravityMetersPerSecondSquared, double spatialSurfaceWaterMassKilograms = 0.0) noexcept {
    const double carbonDioxideMass = std::max(0.0, state.atmosphericCarbonDioxideMassKilograms);
    const double nitrogenMass = std::max(0.0, state.atmosphericNitrogenMassKilograms);
    const double oxygenMass = std::max(0.0, state.atmosphericOxygenMassKilograms);
    const double rawSilicateVaporMass = std::max(0.0, state.atmosphericSilicateVaporMassKilograms);
    const double initialWaterVaporMass = std::max(0.0, state.atmosphericWaterVaporMassKilograms);
    const double initialCondensedWaterMass =
        std::max(0.0, state.condensedSurfaceWaterMassKilograms) + std::max(0.0, spatialSurfaceWaterMassKilograms);
    const double waterSaturationPressure = computeWaterSaturationVaporPressurePascals(temperatureKelvin);
    const double silicateSaturationPressure = computeSilicateSaturationVaporPressurePascals(temperatureKelvin);
    double effectiveWaterVaporMass = initialWaterVaporMass;
    double silicateVaporMass = rawSilicateVaporMass;
    const bool hasActiveSilicateVapor = (rawSilicateVaporMass > 0.0 && temperatureKelvin >= 1200.0);
    for (int phaseIteration = 0; phaseIteration < (hasActiveSilicateVapor ? 3 : 1); ++phaseIteration) {
        silicateVaporMass =
            hasActiveSilicateVapor
                ? std::min(rawSilicateVaporMass,
                           computeDaltonSaturatedSilicateVaporMassKilograms(
                               effectiveWaterVaporMass, carbonDioxideMass, nitrogenMass, silicateSaturationPressure,
                               surfaceAreaSquareMeters, surfaceGravityMetersPerSecondSquared, oxygenMass))
                : 0.0;
        const GasColumnInventory dryGas =
            computeDryGasColumnInventory(carbonDioxideMass, nitrogenMass, silicateVaporMass, oxygenMass);
        effectiveWaterVaporMass = equilibrateDaltonWaterVaporPhase(
                                      initialWaterVaporMass, initialCondensedWaterMass, dryGas, waterSaturationPressure,
                                      surfaceAreaSquareMeters, surfaceGravityMetersPerSecondSquared)
                                      .atmosphericWaterVaporMassKilograms;
    }
    return {effectiveWaterVaporMass, silicateVaporMass};
}

} // namespace derivean::simulation::columnAtmosphere
