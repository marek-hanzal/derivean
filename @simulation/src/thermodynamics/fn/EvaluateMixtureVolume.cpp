#include "thermodynamics/fn/EnergyTemperatureInternal.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamics/fn/HighwayMathBatch.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "thermodynamics/schema/BoundComposition.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::thermodynamics::detail {

std::pair<double, double> evaluateVolumeAndPressureDerivativeAtTemperature(std::span<const BoundComponent> items,
                                                                           std::span<const MeltingInterval> intervals,
                                                                           double pressurePascals,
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

} // namespace derivean::simulation::thermodynamics::detail
