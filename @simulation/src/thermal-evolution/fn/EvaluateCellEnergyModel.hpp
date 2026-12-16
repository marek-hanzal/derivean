#pragma once

#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"

#include <algorithm>
#include <cstddef>
#include <expected>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::thermalEvolution {

// Per-component piecewise-linear melting band term at a fixed cell pressure.
struct ComponentCaloricBand {
    double solidusKelvin = 0.0;
    double liquidusKelvin = 0.0;
    double latentHeatJoules = 0.0;
    double latentSlopeJoulesPerKelvin = 0.0;
    double massFraction = 0.0;
    double liquidFractionSlopePerKelvin = 0.0;
};

// Fast precomputed caloric representation U_i(P_i, T_i) and dU_i/dT_i for every cell.
// Uses the exact piecewise-linear Simon-Glatzel + constant-cp EOS from MaterialEvaluation.hpp.
struct CellCaloricTable {
    std::vector<double> baseHeatCapacityJoulesPerKelvin;
    std::vector<double> maximumSupportedTemperatureKelvin;
    std::vector<std::size_t> bandOffsets;
    std::vector<ComponentCaloricBand> bands;
};

[[nodiscard]] std::expected<CellCaloricTable, std::string> buildCellCaloricTable(
    const world::MaterialFields& fields, std::span<const double> pressuresPascals,
    std::span<const thermodynamics::ComponentLaw> laws, core::WorkQueue* workQueue = nullptr);

// Updates one cell's melting bands after its pressure changes (e.g., while crossing a melting band).
void updateCellCaloricBandsForPressure(CellCaloricTable& table, std::size_t cellIndex,
                                       const world::MaterialFields& fields, double pressurePascals,
                                       std::span<const thermodynamics::ComponentLaw> laws);

// Returns {internalEnergyJoules, effectiveHeatCapacityJoulesPerKelvin} at temperatureKelvin.
[[nodiscard]] inline std::pair<double, double> evaluateCellEnergyAndHeatCapacity(const CellCaloricTable& table,
                                                                                 std::size_t cellIndex,
                                                                                 double temperatureKelvin) noexcept {
    const double baseCapacity = table.baseHeatCapacityJoulesPerKelvin[cellIndex];
    double internalEnergyJoules = baseCapacity * temperatureKelvin;
    double heatCapacityJoulesPerKelvin = baseCapacity;

    const std::size_t begin = table.bandOffsets[cellIndex];
    const std::size_t end = table.bandOffsets[cellIndex + 1U];
    for (std::size_t bandIndex = begin; bandIndex < end; ++bandIndex) {
        const auto& band = table.bands[bandIndex];
        if (temperatureKelvin <= band.solidusKelvin) {
            continue;
        }
        if (temperatureKelvin >= band.liquidusKelvin) {
            internalEnergyJoules += band.latentHeatJoules;
        } else {
            const double liquidFraction =
                thermodynamics::liquidMassFraction(temperatureKelvin, band.solidusKelvin, band.liquidusKelvin);
            internalEnergyJoules += band.latentHeatJoules * liquidFraction;
            heatCapacityJoulesPerKelvin += band.latentSlopeJoulesPerKelvin;
        }
    }
    return {internalEnergyJoules, heatCapacityJoulesPerKelvin};
}

// Returns {liquidMassFraction, d(liquidMassFraction)/d(temperatureKelvin)} at temperatureKelvin.
[[nodiscard]] inline std::pair<double, double> evaluateCellLiquidFractionAndDerivative(
    const CellCaloricTable& table, std::size_t cellIndex, double temperatureKelvin) noexcept {
    double liquidFraction = 0.0;
    double liquidFractionDerivative = 0.0;
    const std::size_t begin = table.bandOffsets[cellIndex];
    const std::size_t end = table.bandOffsets[cellIndex + 1U];
    for (std::size_t bandIndex = begin; bandIndex < end; ++bandIndex) {
        const auto& band = table.bands[bandIndex];
        if (temperatureKelvin <= band.solidusKelvin) {
            continue;
        }
        if (temperatureKelvin >= band.liquidusKelvin) {
            liquidFraction += band.massFraction;
        } else {
            const double bandLiquid =
                thermodynamics::liquidMassFraction(temperatureKelvin, band.solidusKelvin, band.liquidusKelvin);
            liquidFraction += band.massFraction * bandLiquid;
            liquidFractionDerivative += band.liquidFractionSlopePerKelvin;
        }
    }
    return {std::clamp(liquidFraction, 0.0, 1.0), liquidFractionDerivative};
}

// Returns true if temperatureKelvin lies inside or close to any component melting band of cellIndex.
[[nodiscard]] bool isCellNearMeltingBand(const CellCaloricTable& table, std::size_t cellIndex,
                                         double temperatureKelvin) noexcept;

} // namespace derivean::simulation::thermalEvolution
