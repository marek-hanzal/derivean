// Cohesive multi-component internal energy, temperature, and volume-pressure inversion owner (653 lines):
// solves piecewise-smooth melting-band temperature, zero-pressure Reuss anchor, constant-temperature bracket
// volume evaluation, and Murnaghan pressure derivatives using Highway SIMD batches (see docs/credits.md).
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
                                                            double liquidFraction, double coldCompressionFactor,
                                                            double meltingFactor) noexcept {
        const auto& equation = *item.equation;
        const double thermalDelta =
            equation.thermalExpansionCoefficientPerKelvin * (temperatureKelvin - equation.referenceTemperatureKelvin);
        const double coldTerm = meltingFactor * coldCompressionFactor;
        const double thermalCompressionFactor = coldCompressionFactor * coldCompressionFactor;
        const double thermalTerm = thermalDelta * thermalCompressionFactor;
        const double scaledVolume = std::max(coldTerm + thermalTerm, 1.0e-12);
        const double density = equation.referenceDensityKilogramsPerCubicMeter / scaledVolume;
        const double componentVolume = item.massKilograms * (1.0 / density);
        world::accumulate(volume, componentVolume);

        double coldCompressionSlope = 0.0;
        if (equation.referenceBulkModulusPascals > 0.0 && pressurePascals >= 0.0) {
            const double bulkModulusAtPressure =
                equation.referenceBulkModulusPascals + equation.bulkModulusPressureDerivative * pressurePascals;
            coldCompressionSlope = -1.0 / bulkModulusAtPressure;
        }
        double totalLiquidFractionSlope = 0.0;
        if (temperatureKelvin > interval.solidusKelvin && temperatureKelvin < interval.liquidusKelvin) {
            const double bandWidth = interval.liquidusKelvin - interval.solidusKelvin;
            const double partialPressure = -((1.0 - liquidFraction) * interval.solidusPressureSlopeKelvinPerPascal +
                                             liquidFraction * interval.liquidusPressureSlopeKelvinPerPascal) /
                                           bandWidth;
            totalLiquidFractionSlope = partialPressure + temperaturePressureSlope / bandWidth;
        }
        const double effectiveMeltingExpansion =
            effectiveMeltingExpansionAtCompression(equation, coldCompressionFactor);
        const double negativeMeltingCompressionSlope =
            (equation.meltingExpansionFraction < 0.0 && liquidFraction > 0.0)
                ? (2.0 * effectiveMeltingExpansion * liquidFraction * coldCompressionSlope)
                : 0.0;
        const double scaledVolumeDerivative =
            coldTerm * (effectiveMeltingExpansion * totalLiquidFractionSlope + coldCompressionSlope +
                        negativeMeltingCompressionSlope) +
            (equation.thermalExpansionCoefficientPerKelvin * thermalCompressionFactor) * temperaturePressureSlope +
            2.0 * thermalTerm * coldCompressionSlope;
        volumePressureDerivative +=
            (item.massKilograms / equation.referenceDensityKilogramsPerCubicMeter) * scaledVolumeDerivative;
    };

    const std::size_t itemCount = items.size();
    if (itemCount <= inlineCompositionCapacity) {
        alignas(64) std::array<double, inlineCompositionCapacity> compressionLogarithmArguments{};
        alignas(64) std::array<double, inlineCompositionCapacity> compressionLogarithmValues{};
        alignas(64) std::array<double, inlineCompositionCapacity> negativeCompressionLogarithms{};
        alignas(64) std::array<double, inlineCompositionCapacity> coldCompressionFactors{};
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
            liquidFractions[index] =
                liquidMassFraction(temperatureKelvin, interval.solidusKelvin, interval.liquidusKelvin);
            double compressionLogarithm = 0.0;
            if (hasCompressionLogarithm[index] != 0U) {
                compressionLogarithm =
                    compressionLogarithmValues[logarithmSlot[index]] / equation.bulkModulusPressureDerivative;
            } else if (pressurePascals > 0.0 && equation.referenceBulkModulusPascals > 0.0) {
                compressionLogarithm = pressurePascals / equation.referenceBulkModulusPascals;
            }
            negativeCompressionLogarithms[index] = -compressionLogarithm;
        }
        evaluateExponentialBatchHighway(negativeCompressionLogarithms.data(), coldCompressionFactors.data(), itemCount);

        for (std::size_t index = 0U; index < itemCount; ++index) {
            const auto& item = items[index];
            const auto& equation = *item.equation;
            const double liquidFraction = liquidFractions[index];
            const double meltingFactor =
                meltingExpansionFactorAtCompression(equation, coldCompressionFactors[index], liquidFraction);
            accumulateComponentVolumeAndDerivative(item, intervals[index], liquidFraction,
                                                   coldCompressionFactors[index], meltingFactor);
        }
        return {world::combined(volume), volumePressureDerivative};
    }

    for (std::size_t index = 0U; index < itemCount; ++index) {
        const auto& item = items[index];
        const auto& equation = *item.equation;
        const auto& interval = intervals[index];
        const double liquidFraction =
            liquidMassFraction(temperatureKelvin, interval.solidusKelvin, interval.liquidusKelvin);
        const double coldCompressionFactor = std::exp(-compressionLogarithmAtPressure(equation, pressurePascals));
        const double meltingFactor =
            meltingExpansionFactorAtCompression(equation, coldCompressionFactor, liquidFraction);
        accumulateComponentVolumeAndDerivative(item, interval, liquidFraction, coldCompressionFactor, meltingFactor);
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

[[nodiscard]] MeltingInterval computeZeroPressureMeltingInterval(const MaterialEquationOfState& equation) noexcept {
    const double solidusKelvin = equation.solidus.referenceTemperatureKelvin;
    const double minimumLiquidusKelvin = solidusKelvin + equation.meltingBandKelvin;
    const double liquidusKelvin = equation.liquidus
                                      ? std::max(equation.liquidus->referenceTemperatureKelvin, minimumLiquidusKelvin)
                                      : minimumLiquidusKelvin;
    return {solidusKelvin, liquidusKelvin, 0.0, 0.0};
}

[[nodiscard]] double solveSingleComponentTemperature(const BoundComponent& item, const MeltingInterval& interval,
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

[[nodiscard]] double solvePureSolidTemperature(std::span<const BoundComponent> items, double baseHeatCapacity,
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

[[nodiscard]] double solvePureLiquidTemperature(std::span<const BoundComponent> items, double baseHeatCapacity,
                                                double fullLatentHeat, double maximumLiquidusKelvin,
                                                double internalEnergyJoules) noexcept {
    const double initial = (internalEnergyJoules - fullLatentHeat) / baseHeatCapacity;
    world::CompensatedSum energyAtInitial;
    for (const auto& item : items) {
        world::accumulate(energyAtInitial,
                          item.massKilograms * specificInternalEnergyJoulesPerKilogram(*item.equation, initial, 1.0));
    }
    const double residual = world::combined(energyAtInitial) - internalEnergyJoules;
    return std::max(maximumLiquidusKelvin, initial - residual / baseHeatCapacity);
}
} // namespace

ConstantTemperatureVolumeContext prepareConstantTemperatureVolumeContext(const BoundComposition& composition,
                                                                         double lowerPressurePascals,
                                                                         double upperPressurePascals,
                                                                         double internalEnergyJoules) noexcept {
    ConstantTemperatureVolumeContext context{};
    const auto items = activeComponents(composition);
    const std::size_t itemCount = items.size();
    if (itemCount == 0U || itemCount > inlineCompositionCapacity || !(lowerPressurePascals >= 0.0) ||
        !(upperPressurePascals >= lowerPressurePascals)) {
        return context;
    }

    double temperatureKelvin = 0.0;
    double uniformLiquidFraction = 0.0;
    if (itemCount == 1U) {
        const auto& item = items[0U];
        const auto& equation = *item.equation;
        if (!(internalEnergyJoules > 0.0)) {
            temperatureKelvin = 0.0;
            uniformLiquidFraction = 0.0;
        } else {
            const double specificEnergy = internalEnergyJoules / item.massKilograms;
            const double heatCapacity = equation.specificHeatCapacityJoulesPerKilogramKelvin;
            const double latentHeat = equation.latentHeatOfFusionJoulesPerKilogram;
            constexpr double boundaryMargin = 16.0 * std::numeric_limits<double>::epsilon();
            const double solidusAtLower =
                (specificEnergy < (heatCapacity * equation.solidus.referenceTemperatureKelvin) * (1.0 - boundaryMargin))
                    ? equation.solidus.referenceTemperatureKelvin
                    : solidusTemperatureKelvin(equation, lowerPressurePascals);
            if (specificEnergy < (heatCapacity * solidusAtLower) * (1.0 - boundaryMargin)) {
                temperatureKelvin = specificEnergy / heatCapacity;
                uniformLiquidFraction = 0.0;
            } else {
                const double liquidusAtUpper = liquidusTemperatureKelvin(equation, upperPressurePascals);
                if (specificEnergy > (heatCapacity * liquidusAtUpper + latentHeat) * (1.0 + boundaryMargin)) {
                    temperatureKelvin = (specificEnergy - latentHeat) / heatCapacity;
                    uniformLiquidFraction = 1.0;
                } else {
                    return context;
                }
            }
        }
    } else {
        world::CompensatedSum totalHeatCapacity;
        world::CompensatedSum totalLatentHeat;
        double minimumSolidusAtZero = std::numeric_limits<double>::infinity();
        for (std::size_t index = 0U; index < itemCount; ++index) {
            const auto& item = items[index];
            minimumSolidusAtZero = std::min(minimumSolidusAtZero, item.equation->solidus.referenceTemperatureKelvin);
            world::accumulate(totalHeatCapacity,
                              item.massKilograms * item.equation->specificHeatCapacityJoulesPerKilogramKelvin);
            world::accumulate(totalLatentHeat, item.massKilograms * item.equation->latentHeatOfFusionJoulesPerKilogram);
        }
        const double baseHeatCapacity = world::combined(totalHeatCapacity);
        const double fullLatentHeat = world::combined(totalLatentHeat);
        constexpr double boundaryMargin = 16.0 * std::numeric_limits<double>::epsilon();
        if (!(internalEnergyJoules > 0.0) ||
            internalEnergyJoules < (baseHeatCapacity * minimumSolidusAtZero) * (1.0 - boundaryMargin)) {
            temperatureKelvin =
                solvePureSolidTemperature(items, baseHeatCapacity, minimumSolidusAtZero, internalEnergyJoules);
            uniformLiquidFraction = 0.0;
        } else {
            double minimumSolidusAtLower = std::numeric_limits<double>::infinity();
            for (std::size_t index = 0U; index < itemCount; ++index) {
                minimumSolidusAtLower = std::min(
                    minimumSolidusAtLower, solidusTemperatureKelvin(*items[index].equation, lowerPressurePascals));
            }
            if (internalEnergyJoules < (baseHeatCapacity * minimumSolidusAtLower) * (1.0 - boundaryMargin)) {
                temperatureKelvin =
                    solvePureSolidTemperature(items, baseHeatCapacity, minimumSolidusAtLower, internalEnergyJoules);
                uniformLiquidFraction = 0.0;
            } else {
                double maximumLiquidusAtUpper = 0.0;
                for (std::size_t index = 0U; index < itemCount; ++index) {
                    maximumLiquidusAtUpper =
                        std::max(maximumLiquidusAtUpper,
                                 liquidusTemperatureKelvin(*items[index].equation, upperPressurePascals));
                }
                const double liquidLowerBoundEnergy = baseHeatCapacity * maximumLiquidusAtUpper + fullLatentHeat;
                if (internalEnergyJoules > liquidLowerBoundEnergy * (1.0 + boundaryMargin)) {
                    temperatureKelvin = solvePureLiquidTemperature(items, baseHeatCapacity, fullLatentHeat,
                                                                   maximumLiquidusAtUpper, internalEnergyJoules);
                    uniformLiquidFraction = 1.0;
                } else {
                    return context;
                }
            }
        }
    }

    context.valid = true;
    context.temperatureKelvin = temperatureKelvin;
    context.itemCount = itemCount;
    context.logarithmCount = 0U;
    for (std::size_t index = 0U; index < itemCount; ++index) {
        const auto& equation = *items[index].equation;
        if (uniformLiquidFraction > 0.0 && equation.meltingExpansionFraction < 0.0) {
            // Pressure-dependent negative melting contraction (c(P)^2 attenuation) falls back to full evaluation.
            return ConstantTemperatureVolumeContext{};
        }
        if (equation.referenceBulkModulusPascals > 0.0 && equation.bulkModulusPressureDerivative > 0.0) {
            context.hasCompressionLogarithm[index] = 1U;
            context.logarithmSlot[index] = context.logarithmCount++;
        }
        context.meltingExpansionFactors[index] =
            (uniformLiquidFraction > 0.0 && equation.meltingExpansionFraction > 0.0)
                ? std::exp(equation.meltingExpansionFraction * uniformLiquidFraction)
                : 1.0;
        context.thermalDeltaVolumes[index] =
            equation.thermalExpansionCoefficientPerKelvin * (temperatureKelvin - equation.referenceTemperatureKelvin);
    }
    return context;
}

double evaluateVolumeAtConstantTemperature(const BoundComposition& composition,
                                           const ConstantTemperatureVolumeContext& context,
                                           double pressurePascals) noexcept {
    const auto items = activeComponents(composition);
    const std::size_t itemCount = context.itemCount;
    alignas(64) std::array<double, inlineCompositionCapacity> compressionLogarithmArguments{};
    alignas(64) std::array<double, inlineCompositionCapacity> compressionLogarithmValues{};
    alignas(64) std::array<double, inlineCompositionCapacity> negativeCompressionLogarithms{};
    alignas(64) std::array<double, inlineCompositionCapacity> coldCompressionFactors{};

    if (pressurePascals > 0.0 && context.logarithmCount > 0U) {
        for (std::size_t index = 0U; index < itemCount; ++index) {
            if (context.hasCompressionLogarithm[index] != 0U) {
                const auto& equation = *items[index].equation;
                compressionLogarithmArguments[context.logarithmSlot[index]] =
                    equation.bulkModulusPressureDerivative * pressurePascals / equation.referenceBulkModulusPascals;
            }
        }
        evaluateLog1pBatchHighway(compressionLogarithmArguments.data(), compressionLogarithmValues.data(),
                                  context.logarithmCount);
    }

    for (std::size_t index = 0U; index < itemCount; ++index) {
        const auto& equation = *items[index].equation;
        double compressionLogarithm = 0.0;
        if (pressurePascals > 0.0) {
            if (context.hasCompressionLogarithm[index] != 0U) {
                compressionLogarithm =
                    compressionLogarithmValues[context.logarithmSlot[index]] / equation.bulkModulusPressureDerivative;
            } else if (equation.referenceBulkModulusPascals > 0.0) {
                compressionLogarithm = pressurePascals / equation.referenceBulkModulusPascals;
            }
        }
        negativeCompressionLogarithms[index] = -compressionLogarithm;
    }
    evaluateExponentialBatchHighway(negativeCompressionLogarithms.data(), coldCompressionFactors.data(), itemCount);

    world::CompensatedSum volume;
    for (std::size_t index = 0U; index < itemCount; ++index) {
        const auto& equation = *items[index].equation;
        const double coldCompressionFactor = coldCompressionFactors[index];
        const double thermalCompressionFactor = coldCompressionFactor * coldCompressionFactor;
        const double scaledVolume = std::max(context.meltingExpansionFactors[index] * coldCompressionFactor +
                                                 context.thermalDeltaVolumes[index] * thermalCompressionFactor,
                                             1.0e-12);
        const double density = equation.referenceDensityKilogramsPerCubicMeter / scaledVolume;
        world::accumulate(volume, items[index].massKilograms * (1.0 / density));
    }
    return world::combined(volume);
}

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
        intervals[0U] = computeZeroPressureMeltingInterval(*items[0U].equation);
        temperatureKelvin = solveSingleComponentTemperature(items[0U], intervals[0U], internalEnergyJoules);
    } else {
        const std::span<double> breakpoints =
            useInline ? std::span{inlineBreakpoints.data(), 2 * itemCount} : std::span{overflowBreakpoints};
        world::CompensatedSum totalHeatCapacity;
        world::CompensatedSum totalLatentHeat;
        double minimumSolidusKelvin = std::numeric_limits<double>::infinity();
        double maximumLiquidusKelvin = 0.0;
        for (std::size_t index = 0U; index < itemCount; ++index) {
            const auto& item = items[index];
            intervals[index] = computeZeroPressureMeltingInterval(*item.equation);
            breakpoints[2 * index] = intervals[index].solidusKelvin;
            breakpoints[2 * index + 1] = intervals[index].liquidusKelvin;
            minimumSolidusKelvin = std::min(minimumSolidusKelvin, intervals[index].solidusKelvin);
            maximumLiquidusKelvin = std::max(maximumLiquidusKelvin, intervals[index].liquidusKelvin);
            world::accumulate(totalHeatCapacity,
                              item.massKilograms * item.equation->specificHeatCapacityJoulesPerKilogramKelvin);
            world::accumulate(totalLatentHeat, item.massKilograms * item.equation->latentHeatOfFusionJoulesPerKilogram);
        }
        temperatureKelvin = solveMultiComponentTemperature(items, intervals, breakpoints, minimumSolidusKelvin,
                                                           maximumLiquidusKelvin, world::combined(totalHeatCapacity),
                                                           world::combined(totalLatentHeat), internalEnergyJoules);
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
        const MeltingInterval interval = pureSolidAtAllPressures ? computeZeroPressureMeltingInterval(equation)
                                                                 : computeMeltingInterval(equation, pressurePascals);
        const double temperatureKelvin = solveSingleComponentTemperature(item, interval, internalEnergyJoules);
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
            intervals[index] = computeZeroPressureMeltingInterval(*items[index].equation);
        }
        const double temperatureKelvin =
            solvePureSolidTemperature(items, baseHeatCapacity, minimumSolidusAtZeroKelvin, internalEnergyJoules);
        const auto [volumeCubicMeters, volumeDerivative] =
            evaluateVolumeAndPressureDerivativeAtTemperature(items, intervals, pressurePascals, temperatureKelvin);
        return {volumeCubicMeters, temperatureKelvin, volumeDerivative};
    }

    const std::span<double> breakpoints =
        useInline ? std::span{inlineBreakpoints.data(), 2 * items.size()} : std::span{overflowBreakpoints};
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
        world::accumulate(totalLatentHeat, item.massKilograms * item.equation->latentHeatOfFusionJoulesPerKilogram);
    }

    const double temperatureKelvin =
        solveMultiComponentTemperature(items, intervals, breakpoints, minimumSolidusKelvin, maximumLiquidusKelvin,
                                       baseHeatCapacity, world::combined(totalLatentHeat), internalEnergyJoules);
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
