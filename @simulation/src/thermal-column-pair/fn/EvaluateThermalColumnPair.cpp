#include "thermal-column-pair/fn/EvaluateThermalColumnPair.hpp"

#include "conductive-heat-exchange/fn/ExchangeConductiveHeat.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "phase-change/fn/PhaseThermodynamics.hpp"
#include "radiating-surface/fn/SolveRadiatingSurfaceTemperature.hpp"
#include "thermal-column/fn/AdvanceThermalColumn.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>

namespace derivean::simulation::thermalColumnPair {

namespace {

struct WorkingColumn {
    std::array<radialCooling::RadialThermalShell, 2> cells;
    double surfaceTemperatureKelvin;
    double emittedEnergyJoulesPerSquareMeter = 0.0;
};

[[nodiscard]] bool isPositiveFinite(double value) noexcept {
    return std::isfinite(value) && value > 0.0;
}

[[nodiscard]] bool isNonnegativeFinite(double value) noexcept {
    return std::isfinite(value) && value >= 0.0;
}

[[nodiscard]] bool isValidConfiguration(const ThermalColumnPairConfiguration& configuration) noexcept {
    const auto& reference = configuration.materialReference;
    return isPositiveFinite(configuration.cellSideMeters) && isPositiveFinite(configuration.maximumStepSeconds) &&
        isNonnegativeFinite(configuration.firstInitialTemperatureKelvin) &&
        isNonnegativeFinite(configuration.secondInitialTemperatureKelvin) &&
        isPositiveFinite(reference.densityKilogramsPerCubicMeter) &&
        isPositiveFinite(reference.specificHeatCapacityJoulesPerKilogramKelvin) &&
        isPositiveFinite(reference.thermalConductivityWattsPerMeterKelvin) &&
        isNonnegativeFinite(reference.initialTemperatureKelvin) &&
        isNonnegativeFinite(reference.emissivity) && reference.emissivity <= 1.0 &&
        isNonnegativeFinite(reference.phaseChange.solidusKelvin) &&
        std::isfinite(reference.phaseChange.liquidusKelvin) &&
        reference.phaseChange.liquidusKelvin > reference.phaseChange.solidusKelvin &&
        isNonnegativeFinite(reference.phaseChange.fusionEnthalpyJoulesPerKilogram);
}

[[nodiscard]] WorkingColumn makeColumn(double sideMeters, double capacity, double conductance,
    double temperatureDropKelvin, double surfaceTemperatureKelvin) noexcept {
    const radialCooling::RadialThermalShell upper{.midpointDepthMeters = 0.5 * sideMeters,
        .heatCapacityJoulesPerSquareMeterKelvin = capacity, .inwardConductanceWattsPerSquareMeterKelvin = conductance,
        .temperatureDropKelvin = temperatureDropKelvin};
    const radialCooling::RadialThermalShell lower{.midpointDepthMeters = 1.5 * sideMeters,
        .heatCapacityJoulesPerSquareMeterKelvin = capacity, .temperatureDropKelvin = temperatureDropKelvin};
    return {{upper, lower}, surfaceTemperatureKelvin};
}

[[nodiscard]] bool advanceColumn(WorkingColumn& column, const thermalSphere::ThermalSphereProperties& reference,
    double surfaceResistance, double stepSeconds) noexcept {
    const auto surface = thermalColumn::advanceThermalColumn(column.cells, reference, surfaceResistance, stepSeconds);
    if (!surface) {
        return false;
    }
    column.surfaceTemperatureKelvin = *surface;
    column.emittedEnergyJoulesPerSquareMeter +=
        stepSeconds * material::computeRadiativeHeatFluxWattsPerSquareMeter(reference.emissivity, *surface, 0.0);
    return std::isfinite(column.emittedEnergyJoulesPerSquareMeter);
}

[[nodiscard]] ThermalColumnReadings measureColumn(
    const WorkingColumn& column, const thermalSphere::ThermalSphereProperties& reference) noexcept {
    const double upperTemperature = reference.initialTemperatureKelvin - column.cells.front().temperatureDropKelvin;
    const double lowerTemperature = reference.initialTemperatureKelvin - column.cells.back().temperatureDropKelvin;
    const double fusionEquivalentKelvin = reference.phaseChange.fusionEnthalpyJoulesPerKilogram /
        reference.specificHeatCapacityJoulesPerKilogramKelvin;
    const auto stored = [&](double temperature, const radialCooling::RadialThermalShell& cell) {
        const double meltFraction = phaseChange::computeMeltFraction(temperature, reference.phaseChange);
        return cell.heatCapacityJoulesPerSquareMeterKelvin * (temperature + meltFraction * fusionEquivalentKelvin);
    };
    return {column.surfaceTemperatureKelvin, upperTemperature, lowerTemperature,
        stored(upperTemperature, column.cells.front()) + stored(lowerTemperature, column.cells.back()),
        column.emittedEnergyJoulesPerSquareMeter};
}

} // namespace

std::optional<ThermalColumnPairReadings> evaluateThermalColumnPair(
    const ThermalColumnPairConfiguration& configuration, double elapsedSeconds) noexcept {
    // Replaying the laboratory from release has a fixed work budget of at most 65,535 substeps.
    if (!isValidConfiguration(configuration) || !isNonnegativeFinite(elapsedSeconds) ||
        elapsedSeconds / configuration.maximumStepSeconds >= std::numeric_limits<std::uint16_t>::max()) {
        return std::nullopt;
    }
    const auto& reference = configuration.materialReference;
    const double sideMeters = configuration.cellSideMeters;
    // Both the shared face and the outer surface have one square footprint of area.
    const double conductance = reference.thermalConductivityWattsPerMeterKelvin / sideMeters;
    const double surfaceResistance = (0.5 * sideMeters) / reference.thermalConductivityWattsPerMeterKelvin;
    const double capacity = reference.densityKilogramsPerCubicMeter * reference.specificHeatCapacityJoulesPerKilogramKelvin * sideMeters;
    const auto firstSurface = radiatingSurface::solveRadiatingSurfaceTemperature(
        configuration.firstInitialTemperatureKelvin, surfaceResistance, reference.emissivity);
    const auto secondSurface = radiatingSurface::solveRadiatingSurfaceTemperature(
        configuration.secondInitialTemperatureKelvin, surfaceResistance, reference.emissivity);
    if (!firstSurface || !secondSurface || !isPositiveFinite(conductance) || !isPositiveFinite(capacity)) {
        return std::nullopt;
    }
    auto first = makeColumn(sideMeters, capacity, conductance,
        reference.initialTemperatureKelvin - configuration.firstInitialTemperatureKelvin, *firstSurface);
    auto second = makeColumn(sideMeters, capacity, conductance,
        reference.initialTemperatureKelvin - configuration.secondInitialTemperatureKelvin, *secondSurface);
    const double initialEnergy = measureColumn(first, reference).storedEnergyJoulesPerSquareMeter +
        measureColumn(second, reference).storedEnergyJoulesPerSquareMeter;

    double lateralEnergy = 0.0;
    double advancedSeconds = 0.0;
    while (advancedSeconds < elapsedSeconds) {
        const double stepSeconds = std::min(configuration.maximumStepSeconds, elapsedSeconds - advancedSeconds);
        if (advancedSeconds + stepSeconds <= advancedSeconds) {
            return std::nullopt;
        }
        // The two lateral exchanges share no cells. Then each vertical stack conducts and radiates.
        for (std::size_t index = 0; index < first.cells.size(); ++index) {
            const auto exchange = conductiveHeatExchange::exchangeConductiveHeat(reference,
                first.cells[index].temperatureDropKelvin, second.cells[index].temperatureDropKelvin,
                capacity, conductance, stepSeconds);
            if (!exchange) {
                return std::nullopt;
            }
            first.cells[index].temperatureDropKelvin = exchange->firstTemperatureDropKelvin;
            second.cells[index].temperatureDropKelvin = exchange->secondTemperatureDropKelvin;
            lateralEnergy += exchange->firstToSecondJoulesPerSquareMeter;
        }
        if (!advanceColumn(first, reference, surfaceResistance, stepSeconds) ||
            !advanceColumn(second, reference, surfaceResistance, stepSeconds)) {
            return std::nullopt;
        }
        advancedSeconds += stepSeconds;
    }
    const auto firstReadings = measureColumn(first, reference);
    const auto secondReadings = measureColumn(second, reference);
    const double residual = (firstReadings.storedEnergyJoulesPerSquareMeter + secondReadings.storedEnergyJoulesPerSquareMeter - initialEnergy) +
        (firstReadings.emittedEnergyJoulesPerSquareMeter + secondReadings.emittedEnergyJoulesPerSquareMeter);
    if (!std::isfinite(residual) || !std::isfinite(lateralEnergy)) {
        return std::nullopt;
    }
    return ThermalColumnPairReadings{firstReadings, secondReadings, lateralEnergy, residual};
}

} // namespace derivean::simulation::thermalColumnPair
