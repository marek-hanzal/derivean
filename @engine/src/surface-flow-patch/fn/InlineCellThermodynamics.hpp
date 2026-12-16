#pragma once

#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow/schema/SurfaceFlowState.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::surfaceFlowPatch {

// Header-inline mirrors of simulation::surfaceFlow::CellSurfaceThermodynamics piecewise-linear enthalpy helpers
// so tight per-cell thermal-skin loops avoid hundreds of thousands of cross-library calls per real-time tick.
[[nodiscard]] inline double computeRadiativeSkinThicknessMetersInline(double mobileDepthMeters) noexcept {
    if (!std::isfinite(mobileDepthMeters) || !(mobileDepthMeters > 0.0)) {
        return 0.0;
    }
    return std::min(defaultRadiativeSurfaceSkinThicknessMeters, 0.5 * mobileDepthMeters);
}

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

[[nodiscard]] inline double computeCellSpecificInternalEnergyInline(
    const simulation::surfaceFlow::SurfaceFlowCellState& cell, double temperatureKelvin) noexcept {
    const double safeTemperature = std::max(0.0, temperatureKelvin);
    const double liquidFraction = evaluateCellLiquidFractionInline(safeTemperature, cell.solidusTemperatureKelvin,
                                                                   cell.liquidusTemperatureKelvin);
    return std::max(cell.specificHeatCapacityJoulesPerKilogramKelvin, 1.0) * safeTemperature +
           std::max(0.0, cell.latentHeatOfFusionJoulesPerKilogram) * liquidFraction;
}

inline void recoverCellTemperatureAndLiquidFractionInline(const simulation::surfaceFlow::SurfaceFlowCellState& cell,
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

} // namespace derivean::engine::surfaceFlowPatch
