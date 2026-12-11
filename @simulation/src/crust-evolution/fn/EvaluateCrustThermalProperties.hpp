#pragma once

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/EvaluateCrustBuoyancyAndMelting.hpp"
#include "crust-evolution/schema/CrustCellState.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::crustEvolution {

[[nodiscard]] inline double computeCrustColumnMassKilogramsPerSquareMeter(const CrustCellState& cell) noexcept {
    return sanitizeNonNegativeFinite(cell.oceanicBasaltMassPerSquareMeter) +
           sanitizeNonNegativeFinite(cell.continentalFelsicMassPerSquareMeter) +
           sanitizeNonNegativeFinite(cell.sedimentMassPerSquareMeter);
}

// Authoritative sum of per-lithology crustal radiogenic HPE masses [kg/m^2] (BSE-equivalent).
[[nodiscard]] inline double computeCrustRadiogenicMassPerSquareMeter(const CrustCellState& cell) noexcept {
    return sanitizeNonNegativeFinite(cell.oceanicBasaltRadiogenicMassPerSquareMeter) +
           sanitizeNonNegativeFinite(cell.continentalFelsicRadiogenicMassPerSquareMeter) +
           sanitizeNonNegativeFinite(cell.sedimentRadiogenicMassPerSquareMeter);
}

// Single-owner predicate defining solidified crust columns that contribute to global mean crust temperature,
// MCP crustMeanTemperatureKelvin statistics, and interpolated crust temperature surface maps.
[[nodiscard]] inline bool hasSolidCrustTemperatureSample(const CrustCellState& cell) noexcept {
    return std::isfinite(cell.crustThicknessMeters) && cell.crustThicknessMeters >= 1.0 &&
           std::isfinite(cell.crustMeanTemperatureKelvin) && cell.crustMeanTemperatureKelvin > 0.0;
}

// Buoyant continental felsic + sediment series thermal resistance R = h_felsic/k_felsic + h_sed/k_sed [m^2*K/W]
// (Clauser & Huenges 1995; Jaupart & Mareschal 2014).
[[nodiscard]] inline double computeContinentalAndSedimentThermalResistance(const CrustCellState& cell) noexcept {
    const double continentalThickness = computeContinentalThicknessMeters(cell);
    const double sedimentThickness =
        sanitizeNonNegativeFinite(cell.sedimentMassPerSquareMeter) / sedimentDensityKilogramsPerCubicMeter;
    return (continentalThickness / continentalFelsicThermalConductivityWattsPerMeterKelvin) +
           (sedimentThickness / sedimentThermalConductivityWattsPerMeterKelvin);
}

// Single-owner enthalpy-to-temperature inversion for a crustal silicate column [K], shared by per-subcycle
// post-transport phase evaluation and end-of-step summary refreshes.
[[nodiscard]] inline double computeCrustMeanTemperatureFromMassAndEnthalpyKelvin(
    double columnMassKilogramsPerSquareMeter, double columnEnthalpyJoulesPerSquareMeter,
    double initialGuessKelvin = 0.0) noexcept {
    if (columnMassKilogramsPerSquareMeter <= minimumCrustMassColumnKilogramsPerSquareMeter ||
        !std::isfinite(columnMassKilogramsPerSquareMeter) || !std::isfinite(columnEnthalpyJoulesPerSquareMeter) ||
        columnEnthalpyJoulesPerSquareMeter <= 0.0) {
        return 0.0;
    }
    const double sensibleCapacity =
        columnMassKilogramsPerSquareMeter * secularThermal::mantleSpecificHeatCapacityJoulesPerKilogramKelvin;
    const double solidusEnthalpy = sensibleCapacity * secularThermal::mantleEffectiveSolidusTemperatureKelvin;
    if (columnEnthalpyJoulesPerSquareMeter <= solidusEnthalpy) {
        return std::max(secularThermal::minimumPhysicalTemperatureKelvin,
                        columnEnthalpyJoulesPerSquareMeter / sensibleCapacity);
    }
    return secularThermal::invertMantleTemperatureFromEnthalpyKelvin(
        columnEnthalpyJoulesPerSquareMeter, columnMassKilogramsPerSquareMeter, initialGuessKelvin);
}

// Re-invert exact crustal mean temperature from conserved crustal column enthalpy and update instantaneous
// crustal radiogenic surface heat flux [W/m^2].
inline void refreshCrustTemperatureAndRadiogenicFlux(CrustCellState& cell,
                                                     double instantaneousRadiogenicPowerWattsPerKilogram) noexcept {
    const double totalColumnMass = computeCrustColumnMassKilogramsPerSquareMeter(cell);
    cell.crustMeanTemperatureKelvin = computeCrustMeanTemperatureFromMassAndEnthalpyKelvin(
        totalColumnMass, cell.crustColumnEnthalpyJoulesPerSquareMeter, cell.crustMeanTemperatureKelvin);
    cell.crustRadiogenicMassPerSquareMeter =
        sanitizeNonNegativeFinite(cell.oceanicBasaltRadiogenicMassPerSquareMeter) +
        sanitizeNonNegativeFinite(cell.continentalFelsicRadiogenicMassPerSquareMeter) +
        sanitizeNonNegativeFinite(cell.sedimentRadiogenicMassPerSquareMeter);
    const double safeRadiogenicPower = sanitizeNonNegativeFinite(instantaneousRadiogenicPowerWattsPerKilogram);
    cell.crustRadiogenicHeatFluxWattsPerSquareMeter = cell.crustRadiogenicMassPerSquareMeter * safeRadiogenicPower;
}

} // namespace derivean::simulation::crustEvolution
