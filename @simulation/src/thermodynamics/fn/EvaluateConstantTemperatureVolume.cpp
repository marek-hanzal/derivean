#include "thermodynamics/fn/MixtureComposition.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamics/fn/EnergyTemperatureInternal.hpp"
#include "thermodynamics/fn/HighwayMathBatch.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>

namespace derivean::simulation::thermodynamics {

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
                detail::solvePureSolidTemperature(items, baseHeatCapacity, minimumSolidusAtZero, internalEnergyJoules);
            uniformLiquidFraction = 0.0;
        } else {
            double minimumSolidusAtLower = std::numeric_limits<double>::infinity();
            for (std::size_t index = 0U; index < itemCount; ++index) {
                minimumSolidusAtLower = std::min(
                    minimumSolidusAtLower, solidusTemperatureKelvin(*items[index].equation, lowerPressurePascals));
            }
            if (internalEnergyJoules < (baseHeatCapacity * minimumSolidusAtLower) * (1.0 - boundaryMargin)) {
                temperatureKelvin = detail::solvePureSolidTemperature(items, baseHeatCapacity, minimumSolidusAtLower,
                                                                      internalEnergyJoules);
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
                    temperatureKelvin = detail::solvePureLiquidTemperature(
                        items, baseHeatCapacity, fullLatentHeat, maximumLiquidusAtUpper, internalEnergyJoules);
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

} // namespace derivean::simulation::thermodynamics
