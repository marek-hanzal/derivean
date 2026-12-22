#include "thermodynamics/fn/MixtureComposition.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamics/fn/EnergyTemperatureInternal.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <limits>
#include <span>
#include <utility>
#include <vector>

namespace derivean::simulation::thermodynamics {

ZeroPressureAnchor evaluateZeroPressureAnchor(const BoundComposition& composition, double internalEnergyJoules) {
    const auto items = activeComponents(composition);
    const std::size_t itemCount = items.size();

    std::array<MeltingInterval, inlineCompositionCapacity> inlineIntervals{};
    std::vector<MeltingInterval> overflowIntervals;
    std::array<double, 2 * inlineCompositionCapacity> inlineBreakpoints{};
    std::vector<double> overflowBreakpoints;
    const bool useInline = itemCount <= inlineCompositionCapacity;
    if (!useInline) {
        overflowIntervals.resize(itemCount);
        overflowBreakpoints.resize(2 * itemCount);
    }
    const std::span<MeltingInterval> intervals =
        useInline ? std::span{inlineIntervals.data(), itemCount} : std::span{overflowIntervals};

    double temperatureKelvin = 0.0;
    if (itemCount == 1U) {
        intervals[0U] = detail::computeZeroPressureMeltingInterval(*items[0U].equation);
        temperatureKelvin = detail::solveSingleComponentTemperature(items[0U], intervals[0U], internalEnergyJoules);
    } else {
        const std::span<double> breakpoints =
            useInline ? std::span{inlineBreakpoints.data(), 2 * itemCount} : std::span{overflowBreakpoints};
        world::CompensatedSum totalHeatCapacity;
        world::CompensatedSum totalLatentHeat;
        double minimumSolidusKelvin = std::numeric_limits<double>::infinity();
        double maximumLiquidusKelvin = 0.0;
        for (std::size_t index = 0U; index < itemCount; ++index) {
            const auto& item = items[index];
            intervals[index] = detail::computeZeroPressureMeltingInterval(*item.equation);
            breakpoints[2 * index] = intervals[index].solidusKelvin;
            breakpoints[2 * index + 1] = intervals[index].liquidusKelvin;
            minimumSolidusKelvin = std::min(minimumSolidusKelvin, intervals[index].solidusKelvin);
            maximumLiquidusKelvin = std::max(maximumLiquidusKelvin, intervals[index].liquidusKelvin);
            world::accumulate(totalHeatCapacity,
                              item.massKilograms * item.equation->specificHeatCapacityJoulesPerKilogramKelvin);
            world::accumulate(totalLatentHeat, item.massKilograms * item.equation->latentHeatOfFusionJoulesPerKilogram);
        }
        temperatureKelvin = detail::solveMultiComponentTemperature(
            items, intervals, breakpoints, minimumSolidusKelvin, maximumLiquidusKelvin,
            world::combined(totalHeatCapacity), world::combined(totalLatentHeat), internalEnergyJoules);
    }

    world::CompensatedSum volumeAtZero;
    world::CompensatedSum weightedCompliance;
    world::CompensatedSum weightedDerivative;
    const auto accumulateAnchorComponent = [&](const BoundComponent& item, double density) noexcept {
        const auto& equation = *item.equation;
        const double componentVolume = item.massKilograms * (1.0 / density);
        world::accumulate(volumeAtZero, componentVolume);
        if (equation.referenceBulkModulusPascals > 0.0) {
            world::accumulate(weightedCompliance, componentVolume / equation.referenceBulkModulusPascals);
        }
        world::accumulate(weightedDerivative, componentVolume * equation.bulkModulusPressureDerivative);
    };

    for (std::size_t index = 0U; index < itemCount; ++index) {
        const auto& item = items[index];
        const double liquidFraction =
            liquidMassFraction(temperatureKelvin, intervals[index].solidusKelvin, intervals[index].liquidusKelvin);
        const double density = densityKilogramsPerCubicMeter(*item.equation, 0.0, temperatureKelvin, liquidFraction);
        accumulateAnchorComponent(item, density);
    }

    const double totalVolume = world::combined(volumeAtZero);
    const double totalCompliance = world::combined(weightedCompliance);
    const double effectiveBulkModulus =
        (totalVolume > 0.0 && totalCompliance > 0.0) ? (totalVolume / totalCompliance) : 0.0;
    const double effectiveDerivative = (totalVolume > 0.0) ? (world::combined(weightedDerivative) / totalVolume) : 0.0;
    return {totalVolume, temperatureKelvin, effectiveBulkModulus, effectiveDerivative};
}

VolumeTemperatureDerivative evaluateVolumeTemperatureAndDerivativeAtPressure(const BoundComposition& composition,
                                                                             double pressurePascals,
                                                                             double internalEnergyJoules) {
    const auto items = activeComponents(composition);
    if (items.size() == 1U) {
        const auto& item = items.front();
        const auto& equation = *item.equation;
        // Simon-Glatzel solidus is non-decreasing with pressure (exponent >= 0), so any cell strictly below the
        // zero-pressure solidus is pure solid at all pressures without evaluating Simon-Glatzel transcendentals.
        const bool pureSolidAtAllPressures =
            !(internalEnergyJoules > 0.0) ||
            (internalEnergyJoules / item.massKilograms) <=
                equation.specificHeatCapacityJoulesPerKilogramKelvin * equation.solidus.referenceTemperatureKelvin;
        const MeltingInterval interval = pureSolidAtAllPressures
                                             ? detail::computeZeroPressureMeltingInterval(equation)
                                             : detail::computeMeltingInterval(equation, pressurePascals);
        const double temperatureKelvin = detail::solveSingleComponentTemperature(item, interval, internalEnergyJoules);
        const std::array<MeltingInterval, 1> singleInterval{interval};
        const auto [volumeCubicMeters, volumeDerivative] = detail::evaluateVolumeAndPressureDerivativeAtTemperature(
            items, singleInterval, pressurePascals, temperatureKelvin);
        return {volumeCubicMeters, temperatureKelvin, volumeDerivative};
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

    world::CompensatedSum totalHeatCapacity;
    double minimumSolidusAtZeroKelvin = std::numeric_limits<double>::infinity();
    for (std::size_t index = 0U; index < items.size(); ++index) {
        const auto& item = items[index];
        minimumSolidusAtZeroKelvin =
            std::min(minimumSolidusAtZeroKelvin, item.equation->solidus.referenceTemperatureKelvin);
        world::accumulate(totalHeatCapacity,
                          item.massKilograms * item.equation->specificHeatCapacityJoulesPerKilogramKelvin);
    }
    const double baseHeatCapacity = world::combined(totalHeatCapacity);
    constexpr double boundaryMargin = 16.0 * std::numeric_limits<double>::epsilon();
    if (!(internalEnergyJoules > 0.0) ||
        internalEnergyJoules < (baseHeatCapacity * minimumSolidusAtZeroKelvin) * (1.0 - boundaryMargin)) {
        for (std::size_t index = 0U; index < items.size(); ++index) {
            intervals[index] = detail::computeZeroPressureMeltingInterval(*items[index].equation);
        }
        const double temperatureKelvin = detail::solvePureSolidTemperature(
            items, baseHeatCapacity, minimumSolidusAtZeroKelvin, internalEnergyJoules);
        const auto [volumeCubicMeters, volumeDerivative] = detail::evaluateVolumeAndPressureDerivativeAtTemperature(
            items, intervals, pressurePascals, temperatureKelvin);
        return {volumeCubicMeters, temperatureKelvin, volumeDerivative};
    }

    const std::span<double> breakpoints =
        useInline ? std::span{inlineBreakpoints.data(), 2 * items.size()} : std::span{overflowBreakpoints};
    world::CompensatedSum totalLatentHeat;
    double minimumSolidusKelvin = std::numeric_limits<double>::infinity();
    double maximumLiquidusKelvin = 0.0;
    for (std::size_t index = 0U; index < items.size(); ++index) {
        const auto& item = items[index];
        intervals[index] = detail::computeMeltingInterval(*item.equation, pressurePascals);
        breakpoints[2 * index] = intervals[index].solidusKelvin;
        breakpoints[2 * index + 1] = intervals[index].liquidusKelvin;
        minimumSolidusKelvin = std::min(minimumSolidusKelvin, intervals[index].solidusKelvin);
        maximumLiquidusKelvin = std::max(maximumLiquidusKelvin, intervals[index].liquidusKelvin);
        world::accumulate(totalLatentHeat, item.massKilograms * item.equation->latentHeatOfFusionJoulesPerKilogram);
    }

    const double temperatureKelvin = detail::solveMultiComponentTemperature(
        items, intervals, breakpoints, minimumSolidusKelvin, maximumLiquidusKelvin, baseHeatCapacity,
        world::combined(totalLatentHeat), internalEnergyJoules);
    const auto [volumeCubicMeters, volumeDerivative] =
        detail::evaluateVolumeAndPressureDerivativeAtTemperature(items, intervals, pressurePascals, temperatureKelvin);
    return {volumeCubicMeters, temperatureKelvin, volumeDerivative};
}

std::pair<double, double> evaluateVolumeAndTemperatureAtPressure(const BoundComposition& composition,
                                                                 double pressurePascals, double internalEnergyJoules) {
    const auto evaluated =
        evaluateVolumeTemperatureAndDerivativeAtPressure(composition, pressurePascals, internalEnergyJoules);
    return {evaluated.volumeCubicMeters, evaluated.temperatureKelvin};
}

double solveTemperatureForInternalEnergy(const BoundComposition& composition, double pressurePascals,
                                         double internalEnergyJoules) {
    return evaluateVolumeAndTemperatureAtPressure(composition, pressurePascals, internalEnergyJoules).second;
}

} // namespace derivean::simulation::thermodynamics
