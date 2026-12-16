#pragma once

#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"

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
[[nodiscard]] std::pair<double, double> evaluateCellEnergyAndHeatCapacity(const CellCaloricTable& table,
                                                                          std::size_t cellIndex,
                                                                          double temperatureKelvin) noexcept;

// Returns {liquidMassFraction, d(liquidMassFraction)/d(temperatureKelvin)} at temperatureKelvin.
[[nodiscard]] std::pair<double, double> evaluateCellLiquidFractionAndDerivative(const CellCaloricTable& table,
                                                                                std::size_t cellIndex,
                                                                                double temperatureKelvin) noexcept;

// Returns true if temperatureKelvin lies inside or close to any component melting band of cellIndex.
[[nodiscard]] bool isCellNearMeltingBand(const CellCaloricTable& table, std::size_t cellIndex,
                                         double temperatureKelvin) noexcept;

} // namespace derivean::simulation::thermalEvolution
