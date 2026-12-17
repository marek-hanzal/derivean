// Cohesive multi-component internal energy, temperature, and volume-pressure inversion owner (330 lines):
// solves piecewise-smooth melting-band temperature and Murnaghan pressure derivatives using Highway SIMD batches
// (see docs/credits.md, Google Highway).
#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamics/fn/HighwayMathBatch.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "thermodynamics/fn/MixtureComposition.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

namespace derivean::simulation::thermodynamics {
namespace {
struct MeltingInterval {
    double solidusKelvin;
    double liquidusKelvin;
    double solidusPressureSlopeKelvinPerPascal;
    double liquidusPressureSlopeKelvinPerPascal;
};

[[nodiscard]] double simonGlatzelPressureSlope(const SimonGlatzelCurve& curve, double curveTemperatureKelvin,
                                               double pressurePascals) noexcept {
    if (curve.pressureScalePascals > 0.0 && curve.exponent > 0.0 && pressurePascals >= 0.0) {
        return (curve.exponent * curveTemperatureKelvin) / (curve.pressureScalePascals + pressurePascals);
    }
    return 0.0;
}

[[nodiscard]] MeltingInterval computeMeltingInterval(const MaterialEquationOfState& equation,
                                                     double pressurePascals) noexcept {
    const auto [solidusKelvin, liquidusKelvin] = solidusAndLiquidusTemperaturesKelvin(equation, pressurePascals);
    const double solidusSlope = simonGlatzelPressureSlope(equation.solidus, solidusKelvin, pressurePascals);
    const double minimumLiquidusKelvin = solidusKelvin + equation.meltingBandKelvin;
    if (equation.liquidus && liquidusKelvin > minimumLiquidusKelvin) {
        return {solidusKelvin, liquidusKelvin, solidusSlope,
                simonGlatzelPressureSlope(*equation.liquidus, liquidusKelvin, pressurePascals)};
    }
    return {solidusKelvin, liquidusKelvin, solidusSlope, solidusSlope};
}

[[nodiscard]] std::pair<double, double> evaluateVolumeAndPressureDerivativeAtTemperature(
    std::span<const BoundComponent> items, std::span<const MeltingInterval> intervals, double pressurePascals,
    double temperatureKelvin) noexcept {
    double energyPressureNumerator = 0.0;
    double effectiveHeatCapacity = 0.0;
    for (std::size_t index = 0U; index < items.size(); ++index) {
        const auto& equation = *items[index].equation;
        const double mass = items[index].massKilograms;
        effectiveHeatCapacity += mass * equation.specificHeatCapacityJoulesPerKilogramKelvin;
        const auto& interval = intervals[index];
        if (temperatureKelvin > interval.solidusKelvin && temperatureKelvin < interval.liquidusKelvin) {
            const double bandWidth = interval.liquidusKelvin - interval.solidusKelvin;
            const double liquidFraction = (temperatureKelvin - interval.solidusKelvin) / bandWidth;
            const double liquidFractionPressureDerivative =
                -((1.0 - liquidFraction) * interval.solidusPressureSlopeKelvinPerPascal +
                  liquidFraction * interval.liquidusPressureSlopeKelvinPerPascal) /
                bandWidth;
            energyPressureNumerator +=
                mass * equation.latentHeatOfFusionJoulesPerKilogram * liquidFractionPressureDerivative;
            effectiveHeatCapacity += (mass * equation.latentHeatOfFusionJoulesPerKilogram) / bandWidth;
        }
    }
    const double temperaturePressureSlope =
        effectiveHeatCapacity > 0.0 ? (-energyPressureNumerator / effectiveHeatCapacity) : 0.0;

    world::CompensatedSum volume;
    double volumePressureDerivative = 0.0;
    const auto accumulateComponentVolumeAndDerivative = [&](const BoundComponent& item, const MeltingInterval& interval,
                                                            double liquidFraction, double density) noexcept {
        const auto& equation = *item.equation;
        const double componentVolume = item.massKilograms / density;
        world::accumulate(volume, componentVolume);

        double compressionSlope = 0.0;
        if (equation.referenceBulkModulusPascals > 0.0 && pressurePascals >= 0.0) {
            const double modulusAtPressure = equation.referenceBulkModulusPascals +
                                             std::max(0.0, equation.bulkModulusPressureDerivative) * pressurePascals;
            if (modulusAtPressure > 0.0) {
                compressionSlope = 1.0 / modulusAtPressure;
            }
        }
        double totalLiquidFractionSlope = 0.0;
        if (temperatureKelvin > interval.solidusKelvin && temperatureKelvin < interval.liquidusKelvin) {
            const double bandWidth = interval.liquidusKelvin - interval.solidusKelvin;
            const double partialPressure = -((1.0 - liquidFraction) * interval.solidusPressureSlopeKelvinPerPascal +
                                             liquidFraction * interval.liquidusPressureSlopeKelvinPerPascal) /
                                           bandWidth;
            totalLiquidFractionSlope = partialPressure + temperaturePressureSlope / bandWidth;
        }
        const double logDensitySlope = compressionSlope -
                                       equation.thermalExpansionCoefficientPerKelvin * temperaturePressureSlope -
                                       equation.meltingExpansionFraction * totalLiquidFractionSlope;
        volumePressureDerivative -= componentVolume * logDensitySlope;
    };

    const std::size_t itemCount = items.size();
    if (itemCount <= inlineCompositionCapacity) {
        alignas(64) std::array<double, inlineCompositionCapacity> compressionLogarithmArguments{};
        alignas(64) std::array<double, inlineCompositionCapacity> compressionLogarithmValues{};
        alignas(64) std::array<double, inlineCompositionCapacity> densityExponents{};
        alignas(64) std::array<double, inlineCompositionCapacity> densityExponentialValues{};
        std::array<double, inlineCompositionCapacity> liquidFractions{};
        std::array<std::size_t, inlineCompositionCapacity> logarithmSlot{};
        std::array<std::uint8_t, inlineCompositionCapacity> hasCompressionLogarithm{};
        std::size_t logarithmCount = 0U;

        for (std::size_t index = 0U; index < itemCount; ++index) {
            const auto& equation = *items[index].equation;
            if (pressurePascals > 0.0 && equation.referenceBulkModulusPascals > 0.0 &&
                equation.bulkModulusPressureDerivative > 0.0) {
                hasCompressionLogarithm[index] = 1U;
                logarithmSlot[index] = logarithmCount;
                compressionLogarithmArguments[logarithmCount++] =
                    equation.bulkModulusPressureDerivative * pressurePascals / equation.referenceBulkModulusPascals;
            }
        }
        evaluateLog1pBatchHighway(compressionLogarithmArguments.data(), compressionLogarithmValues.data(),
                                  logarithmCount);

        for (std::size_t index = 0U; index < itemCount; ++index) {
            const auto& equation = *items[index].equation;
            const auto& interval = intervals[index];
            const double liquidFraction =
                liquidMassFraction(temperatureKelvin, interval.solidusKelvin, interval.liquidusKelvin);
            liquidFractions[index] = liquidFraction;
            double compressionLogarithm = 0.0;
            if (hasCompressionLogarithm[index] != 0U) {
                compressionLogarithm =
                    compressionLogarithmValues[logarithmSlot[index]] / equation.bulkModulusPressureDerivative;
            } else if (pressurePascals > 0.0 && equation.referenceBulkModulusPascals > 0.0) {
                compressionLogarithm = pressurePascals / equation.referenceBulkModulusPascals;
            }
            const double thermalExponent = -equation.thermalExpansionCoefficientPerKelvin *
                                               (temperatureKelvin - equation.referenceTemperatureKelvin) -
                                           equation.meltingExpansionFraction * liquidFraction;
            densityExponents[index] = compressionLogarithm + thermalExponent;
        }
        evaluateExponentialBatchHighway(densityExponents.data(), densityExponentialValues.data(), itemCount);

        for (std::size_t index = 0U; index < itemCount; ++index) {
            const auto& item = items[index];
            const double density =
                item.equation->referenceDensityKilogramsPerCubicMeter * densityExponentialValues[index];
            accumulateComponentVolumeAndDerivative(item, intervals[index], liquidFractions[index], density);
        }
        return {world::combined(volume), volumePressureDerivative};
    }

    for (std::size_t index = 0U; index < itemCount; ++index) {
        const auto& item = items[index];
        const auto& interval = intervals[index];
        const double liquidFraction =
            liquidMassFraction(temperatureKelvin, interval.solidusKelvin, interval.liquidusKelvin);
        const double density =
            densityKilogramsPerCubicMeter(*item.equation, pressurePascals, temperatureKelvin, liquidFraction);
        accumulateComponentVolumeAndDerivative(item, interval, liquidFraction, density);
    }
    return {world::combined(volume), volumePressureDerivative};
}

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

VolumeTemperatureDerivative evaluateVolumeTemperatureAndDerivativeAtPressure(const BoundComposition& composition,
                                                                             double pressurePascals,
                                                                             double internalEnergyJoules) {
    const auto items = activeComponents(composition);
    if (items.size() == 1U) {
        const auto& item = items.front();
        const auto& equation = *item.equation;
        const MeltingInterval interval = computeMeltingInterval(equation, pressurePascals);
        double temperatureKelvin = 0.0;
        if (internalEnergyJoules > 0.0) {
            const double specificEnergy = internalEnergyJoules / item.massKilograms;
            const double heatCapacity = equation.specificHeatCapacityJoulesPerKilogramKelvin;
            const double latentHeat = equation.latentHeatOfFusionJoulesPerKilogram;
            const double solidusEnergy = heatCapacity * interval.solidusKelvin;
            const double liquidusEnergy = heatCapacity * interval.liquidusKelvin + latentHeat;
            if (specificEnergy <= solidusEnergy) {
                temperatureKelvin = specificEnergy / heatCapacity;
            } else if (specificEnergy >= liquidusEnergy) {
                temperatureKelvin = (specificEnergy - latentHeat) / heatCapacity;
            } else {
                const double slope = heatCapacity + latentHeat / (interval.liquidusKelvin - interval.solidusKelvin);
                temperatureKelvin = std::clamp(interval.solidusKelvin + (specificEnergy - solidusEnergy) / slope,
                                               interval.solidusKelvin, interval.liquidusKelvin);
            }
        }
        const std::array<MeltingInterval, 1> singleInterval{interval};
        const auto [volumeCubicMeters, volumeDerivative] =
            evaluateVolumeAndPressureDerivativeAtTemperature(items, singleInterval, pressurePascals, temperatureKelvin);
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
    const std::span<double> breakpoints =
        useInline ? std::span{inlineBreakpoints.data(), 2 * items.size()} : std::span{overflowBreakpoints};

    world::CompensatedSum totalHeatCapacity;
    world::CompensatedSum totalLatentHeat;
    double minimumSolidusKelvin = std::numeric_limits<double>::infinity();
    double maximumLiquidusKelvin = 0.0;
    for (std::size_t index = 0U; index < items.size(); ++index) {
        const auto& item = items[index];
        intervals[index] = computeMeltingInterval(*item.equation, pressurePascals);
        breakpoints[2 * index] = intervals[index].solidusKelvin;
        breakpoints[2 * index + 1] = intervals[index].liquidusKelvin;
        minimumSolidusKelvin = std::min(minimumSolidusKelvin, intervals[index].solidusKelvin);
        maximumLiquidusKelvin = std::max(maximumLiquidusKelvin, intervals[index].liquidusKelvin);
        world::accumulate(totalHeatCapacity,
                          item.massKilograms * item.equation->specificHeatCapacityJoulesPerKilogramKelvin);
        world::accumulate(totalLatentHeat, item.massKilograms * item.equation->latentHeatOfFusionJoulesPerKilogram);
    }

    const double temperatureKelvin = solveMultiComponentTemperature(
        items, intervals, breakpoints, minimumSolidusKelvin, maximumLiquidusKelvin, world::combined(totalHeatCapacity),
        world::combined(totalLatentHeat), internalEnergyJoules);
    const auto [volumeCubicMeters, volumeDerivative] =
        evaluateVolumeAndPressureDerivativeAtTemperature(items, intervals, pressurePascals, temperatureKelvin);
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
