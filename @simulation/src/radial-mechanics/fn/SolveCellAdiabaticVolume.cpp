// Cohesive adiabatic cell volume solver (417 lines): precomputes pressure-dependent base reference volumes and
// melting bands once per call using Google Highway SIMD exponential batches with O(1) solid/liquid fast paths
// and lazy breakpoint sorting (docs/credits.md).
#include "radial-mechanics/fn/SolveCellAdiabaticVolume.hpp"

#include "thermodynamics/fn/HighwayMathBatch.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "thermodynamics/fn/MixtureComposition.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <utility>
#include <vector>

namespace derivean::simulation::radialMechanics {
namespace {

constexpr std::size_t inlineAdiabaticCapacity = 8U;

struct PrecomputedPressureComponent {
    const thermodynamics::MaterialEquationOfState* equation = nullptr;
    double massKilograms = 0.0;
    double baseReferenceVolumeCubicMeters = 0.0;
    double solidusKelvin = 0.0;
    double liquidusKelvin = 0.0;
    double latentSlopePerKelvin = 0.0;
    double meltingExpansionSlopePerKelvin = 0.0;
};

[[nodiscard]] double minimumProtectedInternalEnergyJoules(double previousInternalEnergyJoules) noexcept {
    return std::max(1.0e-3 * previousInternalEnergyJoules, 1.0);
}

[[nodiscard]] double evaluateTotalEnergyAtTemperature(std::span<const PrecomputedPressureComponent> components,
                                                      double temperatureKelvin) noexcept {
    double energy = 0.0;
    for (const auto& item : components) {
        const double liquidFraction =
            thermodynamics::liquidMassFraction(temperatureKelvin, item.solidusKelvin, item.liquidusKelvin);
        energy += item.massKilograms * thermodynamics::specificInternalEnergyJoulesPerKilogram(
                                           *item.equation, temperatureKelvin, liquidFraction);
    }
    return energy;
}

[[nodiscard]] std::pair<double, double> evaluateVolumeAndEnergyDerivative(
    std::span<const PrecomputedPressureComponent> components, std::span<double> breakpointsStorage,
    std::span<double> breakpointEnergiesStorage, std::size_t& uniqueBreakpointCount, bool& breakpointsSorted,
    bool& interiorBreakpointEnergiesPopulated, double minimumSolidusKelvin, double maximumLiquidusKelvin,
    double totalBaseHeatCapacity, double totalLatentHeat, double internalEnergyJoules) noexcept {
    double temperatureKelvin = 0.0;
    if (internalEnergyJoules > 0.0 && totalBaseHeatCapacity > 0.0) {
        if (components.empty()) {
            temperatureKelvin = internalEnergyJoules / totalBaseHeatCapacity;
        } else {
            const double firstEnergy = totalBaseHeatCapacity * minimumSolidusKelvin;
            if (internalEnergyJoules <= firstEnergy) {
                temperatureKelvin = std::clamp(internalEnergyJoules / totalBaseHeatCapacity, 0.0, minimumSolidusKelvin);
            } else {
                const double lastEnergy = totalBaseHeatCapacity * maximumLiquidusKelvin + totalLatentHeat;
                if (internalEnergyJoules >= lastEnergy) {
                    temperatureKelvin = std::max(maximumLiquidusKelvin,
                                                 (internalEnergyJoules - totalLatentHeat) / totalBaseHeatCapacity);
                } else {
                    if (!breakpointsSorted) {
                        std::size_t rawCount = 0U;
                        for (const auto& item : components) {
                            breakpointsStorage[rawCount++] = item.solidusKelvin;
                            breakpointsStorage[rawCount++] = item.liquidusKelvin;
                        }
                        if (components.size() > 1U) {
                            thermodynamics::sortSmallDoubleValues(breakpointsStorage.subspan(0U, rawCount));
                        }
                        uniqueBreakpointCount = 0U;
                        for (std::size_t index = 0U; index < rawCount; ++index) {
                            const double value = breakpointsStorage[index];
                            if (uniqueBreakpointCount == 0U || value > breakpointsStorage[uniqueBreakpointCount - 1U]) {
                                breakpointsStorage[uniqueBreakpointCount++] = value;
                            }
                        }
                        breakpointsSorted = true;
                    }
                    const auto uniqueBreakpoints = breakpointsStorage.subspan(0U, uniqueBreakpointCount);
                    const auto uniqueEnergies = breakpointEnergiesStorage.subspan(0U, uniqueBreakpointCount);
                    if (!interiorBreakpointEnergiesPopulated) {
                        uniqueEnergies.front() = firstEnergy;
                        uniqueEnergies.back() = lastEnergy;
                        for (std::size_t index = 1U; index + 1U < uniqueBreakpointCount; ++index) {
                            uniqueEnergies[index] =
                                evaluateTotalEnergyAtTemperature(components, uniqueBreakpoints[index]);
                        }
                        interiorBreakpointEnergiesPopulated = true;
                    }
                    double leftTemperature = minimumSolidusKelvin;
                    double leftEnergy = firstEnergy;
                    temperatureKelvin = maximumLiquidusKelvin;
                    for (std::size_t index = 1U; index < uniqueBreakpointCount; ++index) {
                        const double rightTemperature = uniqueBreakpoints[index];
                        const double rightEnergy = uniqueEnergies[index];
                        if (internalEnergyJoules <= rightEnergy) {
                            const double spanEnergy = rightEnergy - leftEnergy;
                            const double weight =
                                spanEnergy > 0.0 ? (internalEnergyJoules - leftEnergy) / spanEnergy : 0.0;
                            temperatureKelvin =
                                std::clamp(leftTemperature + weight * (rightTemperature - leftTemperature),
                                           leftTemperature, rightTemperature);
                            break;
                        }
                        leftTemperature = rightTemperature;
                        leftEnergy = rightEnergy;
                    }
                }
            }
        }
    }

    const std::size_t count = components.size();
    alignas(64) std::array<double, inlineAdiabaticCapacity> inlineExponents{};
    alignas(64) std::array<double, inlineAdiabaticCapacity> inlineExponentialValues{};
    std::vector<double> overflowExponents;
    std::vector<double> overflowExponentialValues;
    double* exponents = inlineExponents.data();
    double* exponentialValues = inlineExponentialValues.data();
    if (count > inlineAdiabaticCapacity) {
        overflowExponents.resize(count);
        overflowExponentialValues.resize(count);
        exponents = overflowExponents.data();
        exponentialValues = overflowExponentialValues.data();
    }

    for (std::size_t index = 0U; index < count; ++index) {
        const auto& item = components[index];
        const auto& equation = *item.equation;
        const double liquidFraction =
            thermodynamics::liquidMassFraction(temperatureKelvin, item.solidusKelvin, item.liquidusKelvin);
        exponents[index] =
            equation.thermalExpansionCoefficientPerKelvin * (temperatureKelvin - equation.referenceTemperatureKelvin) +
            equation.meltingExpansionFraction * liquidFraction;
    }
    thermodynamics::evaluateExponentialBatchHighway(exponents, exponentialValues, count);

    double volumeCubicMeters = 0.0;
    double volumeTemperatureSlope = 0.0;
    double effectiveHeatCapacity = totalBaseHeatCapacity;
    for (std::size_t index = 0U; index < count; ++index) {
        const auto& item = components[index];
        const auto& equation = *item.equation;
        const double componentVolume = item.baseReferenceVolumeCubicMeters * exponentialValues[index];
        volumeCubicMeters += componentVolume;

        double thermalSlope = equation.thermalExpansionCoefficientPerKelvin;
        if (temperatureKelvin > item.solidusKelvin && temperatureKelvin < item.liquidusKelvin) {
            thermalSlope += item.meltingExpansionSlopePerKelvin;
            effectiveHeatCapacity += item.latentSlopePerKelvin;
        }
        volumeTemperatureSlope += componentVolume * thermalSlope;
    }
    const double volumeEnergyDerivative =
        effectiveHeatCapacity > 0.0 ? (volumeTemperatureSlope / effectiveHeatCapacity) : 0.0;
    return {volumeCubicMeters, volumeEnergyDerivative};
}

} // namespace

double computeRealizedAdiabaticInternalEnergy(double previousVolumeCubicMeters, double previousPressurePascals,
                                              double previousInternalEnergyJoules, double targetPressurePascals,
                                              double realizedVolumeCubicMeters, bool* energyFloorApplied) noexcept {
    const double meanPressure = 0.5 * (std::max(0.0, previousPressurePascals) + std::max(0.0, targetPressurePascals));
    const double minimumEnergy = minimumProtectedInternalEnergyJoules(previousInternalEnergyJoules);
    const double rawEnergy =
        previousInternalEnergyJoules - meanPressure * (realizedVolumeCubicMeters - previousVolumeCubicMeters);
    if (energyFloorApplied != nullptr) {
        *energyFloorApplied = rawEnergy < minimumEnergy;
    }
    return std::max(minimumEnergy, rawEnergy);
}

AdiabaticCellSolution solveCellAdiabaticVolume(const thermodynamics::BoundComposition& composition,
                                               double previousVolumeCubicMeters, double previousPressurePascals,
                                               double previousInternalEnergyJoules, double targetPressurePascals) {
    const double clampedTargetPressure = std::clamp(targetPressurePascals, 0.0, composition.maximumPressurePascals);
    const auto items = thermodynamics::activeComponents(composition);
    const std::size_t count = items.size();

    std::array<PrecomputedPressureComponent, inlineAdiabaticCapacity> inlineComponents{};
    std::array<double, inlineAdiabaticCapacity * 2U> inlineBreakpoints{};
    std::array<double, inlineAdiabaticCapacity * 2U> inlineBreakpointEnergies{};
    std::vector<PrecomputedPressureComponent> overflowComponents;
    std::vector<double> overflowBreakpoints;
    std::vector<double> overflowBreakpointEnergies;
    if (count > inlineAdiabaticCapacity) {
        overflowComponents.resize(count);
        overflowBreakpoints.resize(count * 2U);
        overflowBreakpointEnergies.resize(count * 2U);
    }
    const std::span<PrecomputedPressureComponent> components =
        count <= inlineAdiabaticCapacity ? std::span{inlineComponents.data(), count} : std::span{overflowComponents};
    const std::span<double> breakpoints = count <= inlineAdiabaticCapacity
                                              ? std::span{inlineBreakpoints.data(), count * 2U}
                                              : std::span{overflowBreakpoints};
    const std::span<double> breakpointEnergies = count <= inlineAdiabaticCapacity
                                                     ? std::span{inlineBreakpointEnergies.data(), count * 2U}
                                                     : std::span{overflowBreakpointEnergies};

    const std::size_t batchCapacity = count * 3U;
    alignas(64) std::array<double, inlineAdiabaticCapacity * 3U> inlineLogarithmArguments{};
    alignas(64) std::array<double, inlineAdiabaticCapacity * 3U> inlineLogarithmValues{};
    alignas(64) std::array<double, inlineAdiabaticCapacity * 3U> inlineExponentialArguments{};
    alignas(64) std::array<double, inlineAdiabaticCapacity * 3U> inlineExponentialValues{};
    std::array<std::size_t, inlineAdiabaticCapacity> inlineCompressionLogarithmSlot{};
    std::array<std::size_t, inlineAdiabaticCapacity> inlineSolidusLogarithmSlot{};
    std::array<std::size_t, inlineAdiabaticCapacity> inlineLiquidusLogarithmSlot{};
    std::array<std::size_t, inlineAdiabaticCapacity> inlineSolidusExponentialSlot{};
    std::array<std::size_t, inlineAdiabaticCapacity> inlineLiquidusExponentialSlot{};
    std::vector<double> overflowLogarithmArguments;
    std::vector<double> overflowLogarithmValues;
    std::vector<double> overflowExponentialArguments;
    std::vector<double> overflowExponentialValues;
    std::vector<std::size_t> overflowSlots;
    double* logarithmArguments = inlineLogarithmArguments.data();
    double* logarithmValues = inlineLogarithmValues.data();
    double* exponentialArguments = inlineExponentialArguments.data();
    double* exponentialValues = inlineExponentialValues.data();
    std::size_t* compressionLogarithmSlot = inlineCompressionLogarithmSlot.data();
    std::size_t* solidusLogarithmSlot = inlineSolidusLogarithmSlot.data();
    std::size_t* liquidusLogarithmSlot = inlineLiquidusLogarithmSlot.data();
    std::size_t* solidusExponentialSlot = inlineSolidusExponentialSlot.data();
    std::size_t* liquidusExponentialSlot = inlineLiquidusExponentialSlot.data();
    if (count > inlineAdiabaticCapacity) {
        overflowLogarithmArguments.resize(batchCapacity);
        overflowLogarithmValues.resize(batchCapacity);
        overflowExponentialArguments.resize(batchCapacity);
        overflowExponentialValues.resize(batchCapacity);
        overflowSlots.resize(count * 5U);
        logarithmArguments = overflowLogarithmArguments.data();
        logarithmValues = overflowLogarithmValues.data();
        exponentialArguments = overflowExponentialArguments.data();
        exponentialValues = overflowExponentialValues.data();
        compressionLogarithmSlot = overflowSlots.data();
        solidusLogarithmSlot = compressionLogarithmSlot + count;
        liquidusLogarithmSlot = solidusLogarithmSlot + count;
        solidusExponentialSlot = liquidusLogarithmSlot + count;
        liquidusExponentialSlot = solidusExponentialSlot + count;
    }

    constexpr std::size_t unusedBatchSlot = std::numeric_limits<std::size_t>::max();
    std::size_t logarithmCount = 0U;
    for (std::size_t index = 0U; index < count; ++index) {
        const auto& equation = *items[index].equation;
        compressionLogarithmSlot[index] = unusedBatchSlot;
        solidusLogarithmSlot[index] = unusedBatchSlot;
        liquidusLogarithmSlot[index] = unusedBatchSlot;
        if (clampedTargetPressure > 0.0) {
            if (equation.referenceBulkModulusPascals > 0.0 && equation.bulkModulusPressureDerivative > 0.0) {
                compressionLogarithmSlot[index] = logarithmCount;
                logarithmArguments[logarithmCount++] = equation.bulkModulusPressureDerivative * clampedTargetPressure /
                                                       equation.referenceBulkModulusPascals;
            }
            if (equation.solidus.pressureScalePascals > 0.0 && equation.solidus.exponent > 0.0) {
                solidusLogarithmSlot[index] = logarithmCount;
                logarithmArguments[logarithmCount++] = clampedTargetPressure / equation.solidus.pressureScalePascals;
            }
            if (equation.liquidus && equation.liquidus->pressureScalePascals > 0.0 &&
                equation.liquidus->exponent > 0.0) {
                liquidusLogarithmSlot[index] = logarithmCount;
                logarithmArguments[logarithmCount++] = clampedTargetPressure / equation.liquidus->pressureScalePascals;
            }
        }
    }
    thermodynamics::evaluateLog1pBatchHighway(logarithmArguments, logarithmValues, logarithmCount);

    std::size_t exponentialCount = count;
    for (std::size_t index = 0U; index < count; ++index) {
        const auto& equation = *items[index].equation;
        double compressionLogarithm = 0.0;
        if (compressionLogarithmSlot[index] != unusedBatchSlot) {
            compressionLogarithm =
                logarithmValues[compressionLogarithmSlot[index]] / equation.bulkModulusPressureDerivative;
        } else if (clampedTargetPressure > 0.0 && equation.referenceBulkModulusPascals > 0.0) {
            compressionLogarithm = clampedTargetPressure / equation.referenceBulkModulusPascals;
        }
        exponentialArguments[index] = -compressionLogarithm;

        solidusExponentialSlot[index] = unusedBatchSlot;
        liquidusExponentialSlot[index] = unusedBatchSlot;
        if (solidusLogarithmSlot[index] != unusedBatchSlot) {
            solidusExponentialSlot[index] = exponentialCount;
            exponentialArguments[exponentialCount++] =
                equation.solidus.exponent * logarithmValues[solidusLogarithmSlot[index]];
        }
        if (liquidusLogarithmSlot[index] != unusedBatchSlot) {
            liquidusExponentialSlot[index] = exponentialCount;
            exponentialArguments[exponentialCount++] =
                equation.liquidus->exponent * logarithmValues[liquidusLogarithmSlot[index]];
        }
    }
    thermodynamics::evaluateExponentialBatchHighway(exponentialArguments, exponentialValues, exponentialCount);

    double totalBaseHeatCapacity = 0.0;
    double totalLatentHeat = 0.0;
    double minimumSolidusKelvin = std::numeric_limits<double>::infinity();
    double maximumLiquidusKelvin = 0.0;
    for (std::size_t index = 0U; index < count; ++index) {
        const auto& equation = *items[index].equation;
        const double mass = items[index].massKilograms;
        const double solidusKelvin =
            (solidusExponentialSlot[index] != unusedBatchSlot)
                ? (equation.solidus.referenceTemperatureKelvin * exponentialValues[solidusExponentialSlot[index]])
                : equation.solidus.referenceTemperatureKelvin;
        const double minimumLiquidusKelvin = solidusKelvin + equation.meltingBandKelvin;
        double liquidusKelvin = minimumLiquidusKelvin;
        if (equation.liquidus) {
            const double rawLiquidus = (liquidusExponentialSlot[index] != unusedBatchSlot)
                                           ? (equation.liquidus->referenceTemperatureKelvin *
                                              exponentialValues[liquidusExponentialSlot[index]])
                                           : equation.liquidus->referenceTemperatureKelvin;
            liquidusKelvin = std::max(rawLiquidus, minimumLiquidusKelvin);
        }
        const double bandWidth = liquidusKelvin - solidusKelvin;
        components[index] = PrecomputedPressureComponent{
            .equation = &equation,
            .massKilograms = mass,
            .baseReferenceVolumeCubicMeters =
                (mass / equation.referenceDensityKilogramsPerCubicMeter) * exponentialValues[index],
            .solidusKelvin = solidusKelvin,
            .liquidusKelvin = liquidusKelvin,
            .latentSlopePerKelvin =
                bandWidth > 0.0 ? (mass * equation.latentHeatOfFusionJoulesPerKilogram / bandWidth) : 0.0,
            .meltingExpansionSlopePerKelvin = bandWidth > 0.0 ? (equation.meltingExpansionFraction / bandWidth) : 0.0,
        };
        minimumSolidusKelvin = std::min(minimumSolidusKelvin, solidusKelvin);
        maximumLiquidusKelvin = std::max(maximumLiquidusKelvin, liquidusKelvin);
        totalBaseHeatCapacity += mass * equation.specificHeatCapacityJoulesPerKilogramKelvin;
        totalLatentHeat += mass * equation.latentHeatOfFusionJoulesPerKilogram;
    }

    std::size_t uniqueCount = 0U;
    bool breakpointsSorted = false;
    bool interiorEnergiesPopulated = false;

    const auto [isothermalVolume, isothermalVolumeEnergyDerivative] =
        evaluateVolumeAndEnergyDerivative(components, breakpoints, breakpointEnergies, uniqueCount, breakpointsSorted,
                                          interiorEnergiesPopulated, minimumSolidusKelvin, maximumLiquidusKelvin,
                                          totalBaseHeatCapacity, totalLatentHeat, previousInternalEnergyJoules);

    const double meanPressure = 0.5 * (std::max(0.0, previousPressurePascals) + clampedTargetPressure);
    if (!(meanPressure > 0.0) || isothermalVolume == previousVolumeCubicMeters) {
        return {isothermalVolume, previousInternalEnergyJoules};
    }

    const double minimumEnergy = minimumProtectedInternalEnergyJoules(previousInternalEnergyJoules);
    const auto evaluateEnergy = [&](double candidateVolume) noexcept {
        return std::max(minimumEnergy,
                        previousInternalEnergyJoules - meanPressure * (candidateVolume - previousVolumeCubicMeters));
    };

    double lowerVolume = std::min(previousVolumeCubicMeters, isothermalVolume);
    double upperVolume = std::max(previousVolumeCubicMeters, isothermalVolume);
    const double volumeTolerance = 1.0e-13 * std::max(upperVolume, 1.0);
    if (upperVolume - lowerVolume <= volumeTolerance) {
        const double midpointVolume = 0.5 * (lowerVolume + upperVolume);
        return {midpointVolume, evaluateEnergy(midpointVolume)};
    }

    // First-order analytical adiabatic Newton prediction from (V_prev, E_prev) lands within ~1e-8 of the exact root,
    // avoiding 6-10 redundant bisection iterations near isothermalVolume where solid adiabatic solutions reside.
    const double initialSlope = 1.0 + meanPressure * isothermalVolumeEnergyDerivative;
    double currentVolume =
        (std::isfinite(initialSlope) && initialSlope > 0.0)
            ? (previousVolumeCubicMeters - (previousVolumeCubicMeters - isothermalVolume) / initialSlope)
            : (0.5 * (lowerVolume + upperVolume));
    if (!(currentVolume > lowerVolume && currentVolume < upperVolume)) {
        currentVolume = 0.5 * (lowerVolume + upperVolume);
    }

    double previousAbsoluteResidual = std::numeric_limits<double>::infinity();
    bool previousWasNewton = false;
    for (unsigned iteration = 0U; iteration < 16U; ++iteration) {
        const double candidateEnergy = evaluateEnergy(currentVolume);
        const auto [equationVolume, volumeEnergyDerivative] = evaluateVolumeAndEnergyDerivative(
            components, breakpoints, breakpointEnergies, uniqueCount, breakpointsSorted, interiorEnergiesPopulated,
            minimumSolidusKelvin, maximumLiquidusKelvin, totalBaseHeatCapacity, totalLatentHeat, candidateEnergy);
        const double residual = currentVolume - equationVolume;
        const double absoluteResidual = std::abs(residual);
        if (absoluteResidual <= volumeTolerance) {
            return {currentVolume, candidateEnergy};
        }
        if (residual < 0.0) {
            lowerVolume = currentVolume;
        } else {
            upperVolume = currentVolume;
        }
        if (upperVolume - lowerVolume <= volumeTolerance) {
            const double midpointVolume = 0.5 * (lowerVolume + upperVolume);
            return {midpointVolume, evaluateEnergy(midpointVolume)};
        }

        const double slope = candidateEnergy > minimumEnergy ? (1.0 + meanPressure * volumeEnergyDerivative) : 1.0;
        const bool newtonProgressing = !previousWasNewton || (absoluteResidual <= 0.5 * previousAbsoluteResidual);
        const double newtonVolume = currentVolume - residual / slope;
        if (newtonProgressing && std::isfinite(newtonVolume) && newtonVolume > lowerVolume &&
            newtonVolume < upperVolume) {
            currentVolume = newtonVolume;
            previousWasNewton = true;
        } else {
            currentVolume = 0.5 * (lowerVolume + upperVolume);
            previousWasNewton = false;
        }
        previousAbsoluteResidual = absoluteResidual;
    }

    return {currentVolume, evaluateEnergy(currentVolume)};
}

} // namespace derivean::simulation::radialMechanics
