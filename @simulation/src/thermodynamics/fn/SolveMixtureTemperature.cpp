#include "thermodynamics/fn/EnergyTemperatureInternal.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "thermodynamics/fn/MixtureComposition.hpp"

#include <algorithm>
#include <cstddef>
#include <limits>

namespace derivean::simulation::thermodynamics::detail {
namespace {

[[nodiscard]] double simonGlatzelPressureSlope(const SimonGlatzelCurve& curve, double curveTemperatureKelvin,
                                               double pressurePascals) noexcept {
    if (curve.pressureScalePascals > 0.0 && curve.exponent > 0.0 && pressurePascals >= 0.0) {
        return (curve.exponent * curveTemperatureKelvin) / (curve.pressureScalePascals + pressurePascals);
    }
    return 0.0;
}

[[nodiscard]] double evaluateEnergyAtTemperature(std::span<const BoundComponent> items,
                                                 std::span<const MeltingInterval> intervals, double temperatureKelvin) {
    world::CompensatedSum energy;
    for (std::size_t index = 0U; index < items.size(); ++index) {
        const auto& item = items[index];
        const auto& interval = intervals[index];
        const double liquidFraction =
            liquidMassFraction(temperatureKelvin, interval.solidusKelvin, interval.liquidusKelvin);
        world::accumulate(energy, item.massKilograms * specificInternalEnergyJoulesPerKilogram(
                                                           *item.equation, temperatureKelvin, liquidFraction));
    }
    return world::combined(energy);
}

} // namespace

MeltingInterval computeMeltingInterval(const MaterialEquationOfState& equation, double pressurePascals) noexcept {
    const auto [solidusKelvin, liquidusKelvin] = solidusAndLiquidusTemperaturesKelvin(equation, pressurePascals);
    const double solidusSlope = simonGlatzelPressureSlope(equation.solidus, solidusKelvin, pressurePascals);
    const double minimumLiquidusKelvin = solidusKelvin + equation.meltingBandKelvin;
    if (equation.liquidus && liquidusKelvin > minimumLiquidusKelvin) {
        return {solidusKelvin, liquidusKelvin, solidusSlope,
                simonGlatzelPressureSlope(*equation.liquidus, liquidusKelvin, pressurePascals)};
    }
    return {solidusKelvin, liquidusKelvin, solidusSlope, solidusSlope};
}

MeltingInterval computeZeroPressureMeltingInterval(const MaterialEquationOfState& equation) noexcept {
    const double solidusKelvin = equation.solidus.referenceTemperatureKelvin;
    const double minimumLiquidusKelvin = solidusKelvin + equation.meltingBandKelvin;
    const double liquidusKelvin = equation.liquidus
                                      ? std::max(equation.liquidus->referenceTemperatureKelvin, minimumLiquidusKelvin)
                                      : minimumLiquidusKelvin;
    return {solidusKelvin, liquidusKelvin, 0.0, 0.0};
}

double solveSingleComponentTemperature(const BoundComponent& item, const MeltingInterval& interval,
                                       double internalEnergyJoules) noexcept {
    if (!(internalEnergyJoules > 0.0)) {
        return 0.0;
    }
    const auto& equation = *item.equation;
    const double specificEnergy = internalEnergyJoules / item.massKilograms;
    const double heatCapacity = equation.specificHeatCapacityJoulesPerKilogramKelvin;
    const double latentHeat = equation.latentHeatOfFusionJoulesPerKilogram;
    const double solidusEnergy = heatCapacity * interval.solidusKelvin;
    const double liquidusEnergy = heatCapacity * interval.liquidusKelvin + latentHeat;
    if (specificEnergy <= solidusEnergy) {
        return specificEnergy / heatCapacity;
    }
    if (specificEnergy >= liquidusEnergy) {
        return (specificEnergy - latentHeat) / heatCapacity;
    }
    const double slope = heatCapacity + latentHeat / (interval.liquidusKelvin - interval.solidusKelvin);
    return std::clamp(interval.solidusKelvin + (specificEnergy - solidusEnergy) / slope, interval.solidusKelvin,
                      interval.liquidusKelvin);
}

double solvePureSolidTemperature(std::span<const BoundComponent> items, double baseHeatCapacity,
                                 double minimumSolidusKelvin, double internalEnergyJoules) noexcept {
    if (!(internalEnergyJoules > 0.0)) {
        return 0.0;
    }
    const double initial = internalEnergyJoules / baseHeatCapacity;
    world::CompensatedSum energyAtInitial;
    for (const auto& item : items) {
        world::accumulate(energyAtInitial,
                          item.massKilograms * specificInternalEnergyJoulesPerKilogram(*item.equation, initial, 0.0));
    }
    const double residual = world::combined(energyAtInitial) - internalEnergyJoules;
    return std::clamp(initial - residual / baseHeatCapacity, 0.0, minimumSolidusKelvin);
}

double solvePureLiquidTemperature(std::span<const BoundComponent> items, double baseHeatCapacity, double fullLatentHeat,
                                  double maximumLiquidusKelvin, double internalEnergyJoules) noexcept {
    const double initial = (internalEnergyJoules - fullLatentHeat) / baseHeatCapacity;
    world::CompensatedSum energyAtInitial;
    for (const auto& item : items) {
        world::accumulate(energyAtInitial,
                          item.massKilograms * specificInternalEnergyJoulesPerKilogram(*item.equation, initial, 1.0));
    }
    const double residual = world::combined(energyAtInitial) - internalEnergyJoules;
    return std::max(maximumLiquidusKelvin, initial - residual / baseHeatCapacity);
}

double solveMultiComponentTemperature(std::span<const BoundComponent> items, std::span<const MeltingInterval> intervals,
                                      std::span<double> breakpoints, double minimumSolidusKelvin,
                                      double maximumLiquidusKelvin, double baseHeatCapacity, double fullLatentHeat,
                                      double internalEnergyJoules) {
    if (internalEnergyJoules <= 0.0) {
        return 0.0;
    }
    // O(1) pure-solid and pure-liquid fast paths avoid sorting 2N breakpoints and redundant boundary evaluations
    // for the ~90% of planetary cells outside the partial-melt band.
    constexpr double boundaryMargin = 16.0 * std::numeric_limits<double>::epsilon();
    const double solidUpperBoundEnergy = baseHeatCapacity * minimumSolidusKelvin;
    if (internalEnergyJoules < solidUpperBoundEnergy * (1.0 - boundaryMargin)) {
        const double initial = internalEnergyJoules / baseHeatCapacity;
        const double residual = evaluateEnergyAtTemperature(items, intervals, initial) - internalEnergyJoules;
        return std::clamp(initial - residual / baseHeatCapacity, 0.0, minimumSolidusKelvin);
    }
    const double liquidLowerBoundEnergy = baseHeatCapacity * maximumLiquidusKelvin + fullLatentHeat;
    if (internalEnergyJoules > liquidLowerBoundEnergy * (1.0 + boundaryMargin)) {
        const double initial = (internalEnergyJoules - fullLatentHeat) / baseHeatCapacity;
        const double residual = evaluateEnergyAtTemperature(items, intervals, initial) - internalEnergyJoules;
        return std::max(maximumLiquidusKelvin, initial - residual / baseHeatCapacity);
    }

    sortSmallDoubleValues(breakpoints);
    const double firstBreakpoint = breakpoints.front();
    const double firstEnergy = evaluateEnergyAtTemperature(items, intervals, firstBreakpoint);
    if (internalEnergyJoules <= firstEnergy) {
        const double initial = internalEnergyJoules / baseHeatCapacity;
        const double residual = evaluateEnergyAtTemperature(items, intervals, initial) - internalEnergyJoules;
        return std::clamp(initial - residual / baseHeatCapacity, 0.0, firstBreakpoint);
    }

    const double lastBreakpoint = breakpoints.back();
    const double lastEnergy = evaluateEnergyAtTemperature(items, intervals, lastBreakpoint);
    if (internalEnergyJoules >= lastEnergy) {
        const double initial = (internalEnergyJoules - fullLatentHeat) / baseHeatCapacity;
        const double residual = evaluateEnergyAtTemperature(items, intervals, initial) - internalEnergyJoules;
        return std::max(lastBreakpoint, initial - residual / baseHeatCapacity);
    }

    double leftTemperature = firstBreakpoint;
    double leftEnergy = firstEnergy;
    for (std::size_t index = 1U; index < breakpoints.size(); ++index) {
        const double rightTemperature = breakpoints[index];
        if (rightTemperature <= leftTemperature) {
            continue;
        }
        const double rightEnergy = evaluateEnergyAtTemperature(items, intervals, rightTemperature);
        if (internalEnergyJoules <= rightEnergy) {
            world::CompensatedSum intervalSlope;
            for (std::size_t componentIndex = 0U; componentIndex < items.size(); ++componentIndex) {
                const auto& item = items[componentIndex];
                const auto& interval = intervals[componentIndex];
                double slope = item.equation->specificHeatCapacityJoulesPerKilogramKelvin;
                if (interval.solidusKelvin <= leftTemperature && rightTemperature <= interval.liquidusKelvin) {
                    slope += item.equation->latentHeatOfFusionJoulesPerKilogram /
                             (interval.liquidusKelvin - interval.solidusKelvin);
                }
                world::accumulate(intervalSlope, item.massKilograms * slope);
            }
            const double slope = world::combined(intervalSlope);
            const double initial = std::clamp(leftTemperature + (internalEnergyJoules - leftEnergy) / slope,
                                              leftTemperature, rightTemperature);
            const double residual = evaluateEnergyAtTemperature(items, intervals, initial) - internalEnergyJoules;
            return std::clamp(initial - residual / slope, leftTemperature, rightTemperature);
        }
        leftTemperature = rightTemperature;
        leftEnergy = rightEnergy;
    }
    return lastBreakpoint;
}

} // namespace derivean::simulation::thermodynamics::detail
