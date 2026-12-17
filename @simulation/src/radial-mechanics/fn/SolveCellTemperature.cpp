#include "radial-mechanics/fn/SolveCellTemperature.hpp"

#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "thermodynamics/fn/MixtureComposition.hpp"

#include <algorithm>
#include <array>
#include <limits>
#include <vector>

namespace derivean::simulation::radialMechanics {
namespace {

constexpr std::size_t inlineTemperatureSpeciesCapacity = 16U;

} // namespace

double solveCellTemperatureFromSpeciesEnergy(
    std::span<const double> speciesMassesKilograms,
    std::span<const thermodynamics::MaterialEquationOfState* const> speciesEquations, double pressurePascals,
    double internalEnergyJoules, std::span<const PrecomputedSpeciesPressure> precomputedPressures) {
    if (!(internalEnergyJoules > 0.0)) {
        return 0.0;
    }
    const std::size_t speciesCount = speciesMassesKilograms.size();
    const double clampedPressure = std::max(0.0, pressurePascals);
    const bool hasPrecomputed = precomputedPressures.size() == speciesCount;

    std::array<double, inlineTemperatureSpeciesCapacity> solidusArray{};
    std::array<double, inlineTemperatureSpeciesCapacity> liquidusArray{};
    std::array<double, inlineTemperatureSpeciesCapacity * 2U> breakpointArray{};
    std::vector<double> overflowSolidus;
    std::vector<double> overflowLiquidus;
    std::vector<double> overflowBreakpoints;
    if (speciesCount > inlineTemperatureSpeciesCapacity) {
        overflowSolidus.resize(speciesCount);
        overflowLiquidus.resize(speciesCount);
        overflowBreakpoints.resize(speciesCount * 2U);
    }
    const std::span<double> solidus = speciesCount <= inlineTemperatureSpeciesCapacity
                                          ? std::span{solidusArray.data(), speciesCount}
                                          : std::span{overflowSolidus};
    const std::span<double> liquidus = speciesCount <= inlineTemperatureSpeciesCapacity
                                           ? std::span{liquidusArray.data(), speciesCount}
                                           : std::span{overflowLiquidus};
    const std::span<double> breakpoints = speciesCount <= inlineTemperatureSpeciesCapacity
                                              ? std::span{breakpointArray.data(), speciesCount * 2U}
                                              : std::span{overflowBreakpoints};

    double totalHeatCapacity = 0.0;
    double totalLatentHeat = 0.0;
    double minimumSolidusKelvin = std::numeric_limits<double>::infinity();
    double maximumLiquidusKelvin = 0.0;
    std::size_t breakpointCount = 0U;
    for (std::size_t index = 0U; index < speciesCount; ++index) {
        const double mass = speciesMassesKilograms[index];
        const auto* equation = speciesEquations[index];
        if (!(mass > 0.0) || equation == nullptr) {
            solidus[index] = 0.0;
            liquidus[index] = 0.0;
            continue;
        }
        if (hasPrecomputed) {
            solidus[index] = precomputedPressures[index].solidusKelvin;
            liquidus[index] = precomputedPressures[index].liquidusKelvin;
        } else {
            const auto [solidusKelvin, liquidusKelvin] =
                thermodynamics::solidusAndLiquidusTemperaturesKelvin(*equation, clampedPressure);
            solidus[index] = solidusKelvin;
            liquidus[index] = liquidusKelvin;
        }
        minimumSolidusKelvin = std::min(minimumSolidusKelvin, solidus[index]);
        maximumLiquidusKelvin = std::max(maximumLiquidusKelvin, liquidus[index]);
        breakpoints[breakpointCount++] = solidus[index];
        breakpoints[breakpointCount++] = liquidus[index];
        totalHeatCapacity += mass * equation->specificHeatCapacityJoulesPerKilogramKelvin;
        totalLatentHeat += mass * equation->latentHeatOfFusionJoulesPerKilogram;
    }
    if (!(totalHeatCapacity > 0.0)) {
        return 0.0;
    }
    if (breakpointCount == 0U) {
        return internalEnergyJoules / totalHeatCapacity;
    }

    // O(1) pure-solid / pure-liquid fast path: skips sorting and breakpoint energy sweeps for ~90% of mantle/core
    // cells.
    const double firstEnergy = totalHeatCapacity * minimumSolidusKelvin;
    if (internalEnergyJoules <= firstEnergy) {
        return std::clamp(internalEnergyJoules / totalHeatCapacity, 0.0, minimumSolidusKelvin);
    }
    const double lastEnergy = totalHeatCapacity * maximumLiquidusKelvin + totalLatentHeat;
    if (internalEnergyJoules >= lastEnergy) {
        return std::max(maximumLiquidusKelvin, (internalEnergyJoules - totalLatentHeat) / totalHeatCapacity);
    }

    const auto evaluateTotalEnergy = [&](double temperatureKelvin) noexcept {
        double energy = 0.0;
        for (std::size_t index = 0U; index < speciesCount; ++index) {
            const double mass = speciesMassesKilograms[index];
            const auto* equation = speciesEquations[index];
            if (!(mass > 0.0) || equation == nullptr) {
                continue;
            }
            const double liquidFraction =
                thermodynamics::liquidMassFraction(temperatureKelvin, solidus[index], liquidus[index]);
            energy += mass * thermodynamics::specificInternalEnergyJoulesPerKilogram(*equation, temperatureKelvin,
                                                                                     liquidFraction);
        }
        return energy;
    };

    const std::span<double> activeBreakpoints = breakpoints.subspan(0U, breakpointCount);
    thermodynamics::sortSmallDoubleValues(activeBreakpoints);
    const double firstBreakpoint = minimumSolidusKelvin;
    const double lastBreakpoint = maximumLiquidusKelvin;

    double leftTemperature = firstBreakpoint;
    double leftEnergy = firstEnergy;
    for (std::size_t index = 1U; index < breakpointCount; ++index) {
        const double rightTemperature = activeBreakpoints[index];
        if (rightTemperature <= leftTemperature) {
            continue;
        }
        const double rightEnergy = evaluateTotalEnergy(rightTemperature);
        if (internalEnergyJoules <= rightEnergy) {
            const double spanEnergy = rightEnergy - leftEnergy;
            const double weight = spanEnergy > 0.0 ? (internalEnergyJoules - leftEnergy) / spanEnergy : 0.0;
            return std::clamp(leftTemperature + weight * (rightTemperature - leftTemperature), leftTemperature,
                              rightTemperature);
        }
        leftTemperature = rightTemperature;
        leftEnergy = rightEnergy;
    }
    return lastBreakpoint;
}

} // namespace derivean::simulation::radialMechanics
