#pragma once

#include "surface-flow/schema/SurfaceFlowConfiguration.hpp"
#include "surface-flow/schema/SurfaceFlowState.hpp"

#include <algorithm>

namespace derivean::simulation::surfaceFlow {

// Header-inline piecewise-linear enthalpy, liquid-fraction, and temperature recovery helpers shared across
// simulation and real-time engine thermal-skin loops without cross-library call overhead.
[[nodiscard]] inline double evaluateCellLiquidFractionInline(double temperatureKelvin, double solidusKelvin,
                                                             double liquidusKelvin) noexcept {
    if (temperatureKelvin <= solidusKelvin) {
        return 0.0;
    }
    if (temperatureKelvin >= liquidusKelvin || !(liquidusKelvin > solidusKelvin)) {
        return 1.0;
    }
    return (temperatureKelvin - solidusKelvin) / (liquidusKelvin - solidusKelvin);
}

[[nodiscard]] inline double computeCellSpecificInternalEnergyJoulesPerKilogramInline(
    const SurfaceFlowCellState& cell, double temperatureKelvin) noexcept {
    const double safeTemperature = std::max(0.0, temperatureKelvin);
    const double liquidFraction = evaluateCellLiquidFractionInline(safeTemperature, cell.solidusTemperatureKelvin,
                                                                   cell.liquidusTemperatureKelvin);
    return std::max(cell.specificHeatCapacityJoulesPerKilogramKelvin, 1.0) * safeTemperature +
           std::max(0.0, cell.latentHeatOfFusionJoulesPerKilogram) * liquidFraction;
}

inline void recoverCellTemperatureAndLiquidFractionInline(const SurfaceFlowCellState& cell,
                                                          double specificInternalEnergyJoulesPerKilogram,
                                                          double& temperatureKelvinOut,
                                                          double& liquidMassFractionOut) noexcept {
    const double specificHeat = std::max(cell.specificHeatCapacityJoulesPerKilogramKelvin, 1.0);
    const double latentHeat = std::max(0.0, cell.latentHeatOfFusionJoulesPerKilogram);
    const double energy = std::max(0.0, specificInternalEnergyJoulesPerKilogram);
    const double solidusEnergy = specificHeat * cell.solidusTemperatureKelvin;
    const double liquidusEnergy = specificHeat * cell.liquidusTemperatureKelvin + latentHeat;

    if (energy <= solidusEnergy) {
        temperatureKelvinOut = energy / specificHeat;
        liquidMassFractionOut = 0.0;
        return;
    }
    if (energy >= liquidusEnergy || !(cell.liquidusTemperatureKelvin > cell.solidusTemperatureKelvin)) {
        temperatureKelvinOut = std::max(0.0, (energy - latentHeat) / specificHeat);
        liquidMassFractionOut = 1.0;
        return;
    }
    const double bandWidth = cell.liquidusTemperatureKelvin - cell.solidusTemperatureKelvin;
    const double effectiveHeatCapacity = specificHeat + latentHeat / bandWidth;
    temperatureKelvinOut = cell.solidusTemperatureKelvin + (energy - solidusEnergy) / effectiveHeatCapacity;
    liquidMassFractionOut = std::clamp((temperatureKelvinOut - cell.solidusTemperatureKelvin) / bandWidth, 0.0, 1.0);
}

[[nodiscard]] double evaluateCellLiquidFraction(double temperatureKelvin, double solidusKelvin,
                                                double liquidusKelvin) noexcept;

// Specific internal energy [J/kg] of mobile matter with piecewise-linear latent heat across [solidus, liquidus].
[[nodiscard]] double computeCellSpecificInternalEnergyJoulesPerKilogram(const SurfaceFlowCellState& cell,
                                                                        double temperatureKelvin) noexcept;

// Exact closed-form inverse recovering temperature [K] and liquidMassFraction in [0, 1] from specific energy [J/kg].
void recoverCellTemperatureAndLiquidFraction(const SurfaceFlowCellState& cell,
                                             double specificInternalEnergyJoulesPerKilogram,
                                             double& temperatureKelvinOut, double& liquidMassFractionOut) noexcept;

// Resolves the canonical temperature [K] of accretedBedThicknessMeters (falling back to substrate or lock temperature
// when accretedBedTemperatureKelvin <= 0).
[[nodiscard]] double resolveAccretedBedTemperatureKelvin(const SurfaceFlowCellState& cell) noexcept;

// Safeguarded Newton-Raphson Backward-Euler energy balance for Stefan-Boltzmann radiation, solar absorption,
// and substrate conduction on one surface-flow cell.
[[nodiscard]] double solveImplicitCellTemperatureKelvin(const SurfaceFlowCellState& cell, double thermalMassKilograms,
                                                        double areaSquareMeters, double stepDurationSeconds,
                                                        double targetEnergyJoules, double spaceTemperatureKelvin,
                                                        double initialGuessKelvin) noexcept;

// Mass- and elevation-conserving phase transfer between mobileDepthMeters and bedElevationMeters
// (solidifying mobile ridges onto the bed and remelting accreted solid layers when reheated).
void applyConservativePhaseTransfer(SurfaceFlowCellState& cell, double areaSquareMeters, double stepDurationSeconds,
                                    const SurfaceFlowConfiguration& configuration,
                                    double& netSolidifiedVolumeOut) noexcept;

} // namespace derivean::simulation::surfaceFlow
