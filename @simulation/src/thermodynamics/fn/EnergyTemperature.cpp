#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "thermodynamics/fn/MixtureComposition.hpp"
#include <algorithm>
#include <array>
#include <vector>

namespace derivean::simulation::thermodynamics {
namespace {
struct MeltingInterval {
    double solidusKelvin;
    double liquidusKelvin;
};

double evaluateEnergyAtTemperature(std::span<const BoundComponent> items, std::span<const MeltingInterval> intervals,
                                   double temperatureKelvin) {
    world::CompensatedSum energy;
    for (std::size_t index = 0; index < items.size(); ++index) {
        const auto& item = items[index];
        const auto& interval = intervals[index];
        const double liquidFraction =
            liquidMassFraction(temperatureKelvin, interval.solidusKelvin, interval.liquidusKelvin);
        world::accumulate(energy, item.massKilograms * specificInternalEnergyJoulesPerKilogram(
                                                           *item.equation, temperatureKelvin, liquidFraction));
    }
    return world::combined(energy);
}

double evaluateVolumeAtTemperature(std::span<const BoundComponent> items, std::span<const MeltingInterval> intervals,
                                   double pressurePascals, double temperatureKelvin) {
    world::CompensatedSum volume;
    for (std::size_t index = 0; index < items.size(); ++index) {
        const auto& item = items[index];
        const auto& interval = intervals[index];
        const double liquidFraction =
            liquidMassFraction(temperatureKelvin, interval.solidusKelvin, interval.liquidusKelvin);
        const double density =
            densityKilogramsPerCubicMeter(*item.equation, pressurePascals, temperatureKelvin, liquidFraction);
        world::accumulate(volume, item.massKilograms / density);
    }
    return world::combined(volume);
}

double solveMultiComponentTemperature(std::span<const BoundComponent> items, std::span<const MeltingInterval> intervals,
                                      std::span<double> breakpoints, double baseHeatCapacity, double fullLatentHeat,
                                      double internalEnergyJoules) {
    if (internalEnergyJoules <= 0.0) {
        return 0.0;
    }
    std::ranges::sort(breakpoints);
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
    for (std::size_t index = 1; index < breakpoints.size(); ++index) {
        const double rightTemperature = breakpoints[index];
        if (rightTemperature <= leftTemperature) {
            continue;
        }
        const double rightEnergy = evaluateEnergyAtTemperature(items, intervals, rightTemperature);
        if (internalEnergyJoules <= rightEnergy) {
            world::CompensatedSum intervalSlope;
            for (std::size_t componentIndex = 0; componentIndex < items.size(); ++componentIndex) {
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
} // namespace

std::pair<double, double> evaluateVolumeAndTemperatureAtPressure(const BoundComposition& composition,
                                                                 double pressurePascals, double internalEnergyJoules) {
    const auto items = activeComponents(composition);
    if (items.size() == 1) {
        const auto& item = items.front();
        const auto& equation = *item.equation;
        const double solidusKelvin = solidusTemperatureKelvin(equation, pressurePascals);
        const double liquidusKelvin = liquidusTemperatureKelvin(equation, pressurePascals);
        double temperatureKelvin = 0.0;
        if (internalEnergyJoules > 0.0) {
            const double specificEnergy = internalEnergyJoules / item.massKilograms;
            const double heatCapacity = equation.specificHeatCapacityJoulesPerKilogramKelvin;
            const double latentHeat = equation.latentHeatOfFusionJoulesPerKilogram;
            const double solidusEnergy = heatCapacity * solidusKelvin;
            const double liquidusEnergy = heatCapacity * liquidusKelvin + latentHeat;
            if (specificEnergy <= solidusEnergy) {
                temperatureKelvin = specificEnergy / heatCapacity;
            } else if (specificEnergy >= liquidusEnergy) {
                temperatureKelvin = (specificEnergy - latentHeat) / heatCapacity;
            } else {
                const double slope = heatCapacity + latentHeat / (liquidusKelvin - solidusKelvin);
                temperatureKelvin =
                    std::clamp(solidusKelvin + (specificEnergy - solidusEnergy) / slope, solidusKelvin, liquidusKelvin);
            }
        }
        const double liquidFraction = liquidMassFraction(temperatureKelvin, solidusKelvin, liquidusKelvin);
        const double density =
            densityKilogramsPerCubicMeter(equation, pressurePascals, temperatureKelvin, liquidFraction);
        return {item.massKilograms / density, temperatureKelvin};
    }

    std::array<MeltingInterval, inlineCompositionCapacity> inlineIntervals{};
    std::vector<MeltingInterval> overflowIntervals;
    std::array<double, 2 * inlineCompositionCapacity> inlineBreakpoints{};
    std::vector<double> overflowBreakpoints;
    const bool useInline = items.size() <= inlineCompositionCapacity;
    if (!useInline) {
        overflowIntervals.resize(items.size());
        overflowBreakpoints.resize(2 * items.size());
    }
    const std::span<MeltingInterval> intervals =
        useInline ? std::span{inlineIntervals.data(), items.size()} : std::span{overflowIntervals};
    const std::span<double> breakpoints =
        useInline ? std::span{inlineBreakpoints.data(), 2 * items.size()} : std::span{overflowBreakpoints};

    world::CompensatedSum totalHeatCapacity;
    world::CompensatedSum totalLatentHeat;
    for (std::size_t index = 0; index < items.size(); ++index) {
        const auto& item = items[index];
        const double solidusKelvin = solidusTemperatureKelvin(*item.equation, pressurePascals);
        const double liquidusKelvin = liquidusTemperatureKelvin(*item.equation, pressurePascals);
        intervals[index] = {solidusKelvin, liquidusKelvin};
        breakpoints[2 * index] = solidusKelvin;
        breakpoints[2 * index + 1] = liquidusKelvin;
        world::accumulate(totalHeatCapacity,
                          item.massKilograms * item.equation->specificHeatCapacityJoulesPerKilogramKelvin);
        world::accumulate(totalLatentHeat, item.massKilograms * item.equation->latentHeatOfFusionJoulesPerKilogram);
    }

    const double temperatureKelvin =
        solveMultiComponentTemperature(items, intervals, breakpoints, world::combined(totalHeatCapacity),
                                       world::combined(totalLatentHeat), internalEnergyJoules);
    const double volumeCubicMeters = evaluateVolumeAtTemperature(items, intervals, pressurePascals, temperatureKelvin);
    return {volumeCubicMeters, temperatureKelvin};
}

double solveTemperatureForInternalEnergy(const BoundComposition& composition, double pressurePascals,
                                         double internalEnergyJoules) {
    return evaluateVolumeAndTemperatureAtPressure(composition, pressurePascals, internalEnergyJoules).second;
}
} // namespace derivean::simulation::thermodynamics
