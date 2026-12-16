#include "thermal-evolution/fn/EvaluateCellEnergyModel.hpp"

#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermal-evolution/fn/ThermalCellDispatch.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <limits>

namespace derivean::simulation::thermalEvolution {
namespace {

ComponentCaloricBand makeBand(const thermodynamics::MaterialEquationOfState& equation, double massKilograms,
                              double totalCellMassKilograms, double pressurePascals) noexcept {
    const auto [solidusKelvin, liquidusKelvin] =
        thermodynamics::solidusAndLiquidusTemperaturesKelvin(equation, pressurePascals);
    const double latentHeatJoules = massKilograms * equation.latentHeatOfFusionJoulesPerKilogram;
    const double bandWidthKelvin = liquidusKelvin - solidusKelvin;
    const double latentSlope =
        (bandWidthKelvin > 0.0 && latentHeatJoules > 0.0) ? (latentHeatJoules / bandWidthKelvin) : 0.0;
    const double massFraction = totalCellMassKilograms > 0.0 ? (massKilograms / totalCellMassKilograms) : 0.0;
    const double liquidFractionSlope = bandWidthKelvin > 0.0 ? (massFraction / bandWidthKelvin) : 0.0;
    return ComponentCaloricBand{
        .solidusKelvin = solidusKelvin,
        .liquidusKelvin = liquidusKelvin,
        .latentHeatJoules = latentHeatJoules,
        .latentSlopeJoulesPerKelvin = latentSlope,
        .massFraction = massFraction,
        .liquidFractionSlopePerKelvin = liquidFractionSlope,
    };
}

} // namespace

std::expected<CellCaloricTable, std::string> buildCellCaloricTable(const world::MaterialFields& fields,
                                                                   std::span<const double> pressuresPascals,
                                                                   std::span<const thermodynamics::ComponentLaw> laws,
                                                                   core::WorkQueue* workQueue) {
    const std::size_t totalCells = world::cellCount(fields);
    if (totalCells == 0U || pressuresPascals.size() != totalCells ||
        fields.componentOffsets.size() != totalCells + 1U) {
        return std::unexpected("Cell caloric table requires matching material fields and cell pressures");
    }

    CellCaloricTable table{};
    table.baseHeatCapacityJoulesPerKelvin.resize(totalCells, 0.0);
    table.maximumSupportedTemperatureKelvin.resize(totalCells, std::numeric_limits<double>::infinity());
    table.bandOffsets.resize(totalCells + 1U, 0U);
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        std::size_t activeBands = 0U;
        for (const auto& entry : world::componentsAt(fields, cellIndex)) {
            if (entry.kilograms != 0.0) {
                ++activeBands;
            }
        }
        table.bandOffsets[cellIndex + 1U] = table.bandOffsets[cellIndex] + activeBands;
    }
    table.bands.resize(table.bandOffsets[totalCells]);

    FirstCellErrorRecorder errorRecorder{totalCells};
    dispatchThermalCellRanges(totalCells, workQueue, [&](std::size_t beginCell, std::size_t endCell) {
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            std::size_t bandCursor = table.bandOffsets[cellIndex];
            const double pressurePascals = std::max(0.0, pressuresPascals[cellIndex]);
            world::CompensatedSum baseHeatCapacity{};
            double cellMaximumTemperature = std::numeric_limits<double>::infinity();

            const auto components = world::componentsAt(fields, cellIndex);
            const double totalCellMass = world::componentMassKilograms(components);
            for (const auto& entry : components) {
                if (entry.kilograms == 0.0) {
                    continue;
                }
                const auto* equation = thermodynamics::findMaterialEquationOfState(laws, entry.component);
                if (!equation) {
                    errorRecorder.record(cellIndex, std::format("Missing component law {} while building caloric table",
                                                                entry.component));
                    return;
                }
                world::accumulate(baseHeatCapacity,
                                  entry.kilograms * equation->specificHeatCapacityJoulesPerKilogramKelvin);
                cellMaximumTemperature = std::min(cellMaximumTemperature, equation->maximumTemperatureKelvin);
                table.bands[bandCursor++] = makeBand(*equation, entry.kilograms, totalCellMass, pressurePascals);
            }

            const double capacity = world::combined(baseHeatCapacity);
            if (!(capacity > 0.0) || !std::isfinite(capacity)) {
                errorRecorder.record(cellIndex, std::format("Cell {} has non-positive heat capacity", cellIndex));
                return;
            }
            table.baseHeatCapacityJoulesPerKelvin[cellIndex] = capacity;
            table.maximumSupportedTemperatureKelvin[cellIndex] = cellMaximumTemperature;
        }
    });

    if (errorRecorder.message) {
        return std::unexpected(std::move(*errorRecorder.message));
    }
    return table;
}

void updateCellCaloricBandsForPressure(CellCaloricTable& table, std::size_t cellIndex,
                                       const world::MaterialFields& fields, double pressurePascals,
                                       std::span<const thermodynamics::ComponentLaw> laws) {
    const double clampedPressure = std::max(0.0, pressurePascals);
    std::size_t bandCursor = table.bandOffsets[cellIndex];
    const std::size_t bandEnd = table.bandOffsets[cellIndex + 1U];
    const auto components = world::componentsAt(fields, cellIndex);
    const double totalCellMass = world::componentMassKilograms(components);
    for (const auto& entry : components) {
        if (entry.kilograms == 0.0) {
            continue;
        }
        const auto* equation = thermodynamics::findMaterialEquationOfState(laws, entry.component);
        if (!equation) {
            continue;
        }
        if (bandCursor < bandEnd) {
            table.bands[bandCursor++] = makeBand(*equation, entry.kilograms, totalCellMass, clampedPressure);
        }
    }
}

std::pair<double, double> evaluateCellEnergyAndHeatCapacity(const CellCaloricTable& table, std::size_t cellIndex,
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

std::pair<double, double> evaluateCellLiquidFractionAndDerivative(const CellCaloricTable& table, std::size_t cellIndex,
                                                                  double temperatureKelvin) noexcept {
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

bool isCellNearMeltingBand(const CellCaloricTable& table, std::size_t cellIndex, double temperatureKelvin) noexcept {
    const std::size_t begin = table.bandOffsets[cellIndex];
    const std::size_t end = table.bandOffsets[cellIndex + 1U];
    for (std::size_t bandIndex = begin; bandIndex < end; ++bandIndex) {
        const auto& band = table.bands[bandIndex];
        constexpr double pressureShiftMarginKelvin = 150.0;
        if (temperatureKelvin >= band.solidusKelvin - pressureShiftMarginKelvin &&
            temperatureKelvin <= band.liquidusKelvin + pressureShiftMarginKelvin) {
            return true;
        }
    }
    return false;
}

} // namespace derivean::simulation::thermalEvolution
