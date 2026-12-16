// Cohesive adiabatic cell volume solver (~261 lines): precomputes pressure-dependent melting bands once per call
// with O(1) solid/liquid fast paths and lazy interior breakpoint energies.
#include "radial-mechanics/fn/SolveCellAdiabaticVolume.hpp"

#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "thermodynamics/fn/MixtureComposition.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <utility>
#include <vector>

namespace derivean::simulation::radialMechanics {
namespace {

constexpr std::size_t inlineAdiabaticCapacity = 8U;

struct PrecomputedPressureComponent {
    const thermodynamics::MaterialEquationOfState* equation = nullptr;
    double massKilograms = 0.0;
    double compressionLogarithm = 0.0;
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
    std::span<const PrecomputedPressureComponent> components, std::span<const double> uniqueBreakpoints,
    std::span<double> breakpointEnergies, bool& interiorBreakpointEnergiesPopulated, double totalBaseHeatCapacity,
    double totalLatentHeat, double internalEnergyJoules) noexcept {
    double temperatureKelvin = 0.0;
    if (internalEnergyJoules > 0.0 && totalBaseHeatCapacity > 0.0) {
        if (uniqueBreakpoints.empty()) {
            temperatureKelvin = internalEnergyJoules / totalBaseHeatCapacity;
        } else {
            const double firstBreakpoint = uniqueBreakpoints.front();
            const double firstEnergy = totalBaseHeatCapacity * firstBreakpoint;
            if (internalEnergyJoules <= firstEnergy) {
                temperatureKelvin = std::clamp(internalEnergyJoules / totalBaseHeatCapacity, 0.0, firstBreakpoint);
            } else {
                const double lastBreakpoint = uniqueBreakpoints.back();
                const double lastEnergy = totalBaseHeatCapacity * lastBreakpoint + totalLatentHeat;
                if (internalEnergyJoules >= lastEnergy) {
                    temperatureKelvin =
                        std::max(lastBreakpoint, (internalEnergyJoules - totalLatentHeat) / totalBaseHeatCapacity);
                } else {
                    if (!interiorBreakpointEnergiesPopulated) {
                        breakpointEnergies.front() = firstEnergy;
                        breakpointEnergies.back() = lastEnergy;
                        for (std::size_t index = 1U; index + 1U < uniqueBreakpoints.size(); ++index) {
                            breakpointEnergies[index] =
                                evaluateTotalEnergyAtTemperature(components, uniqueBreakpoints[index]);
                        }
                        interiorBreakpointEnergiesPopulated = true;
                    }
                    double leftTemperature = firstBreakpoint;
                    double leftEnergy = firstEnergy;
                    temperatureKelvin = lastBreakpoint;
                    for (std::size_t index = 1U; index < uniqueBreakpoints.size(); ++index) {
                        const double rightTemperature = uniqueBreakpoints[index];
                        const double rightEnergy = breakpointEnergies[index];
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

    double volumeCubicMeters = 0.0;
    double volumeTemperatureSlope = 0.0;
    double effectiveHeatCapacity = totalBaseHeatCapacity;
    for (const auto& item : components) {
        const auto& equation = *item.equation;
        const double liquidFraction =
            thermodynamics::liquidMassFraction(temperatureKelvin, item.solidusKelvin, item.liquidusKelvin);
        const double thermalExponent =
            -equation.thermalExpansionCoefficientPerKelvin * (temperatureKelvin - equation.referenceTemperatureKelvin) -
            equation.meltingExpansionFraction * liquidFraction;
        const double density =
            equation.referenceDensityKilogramsPerCubicMeter * std::exp(item.compressionLogarithm + thermalExponent);
        const double componentVolume = item.massKilograms / density;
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

    double totalBaseHeatCapacity = 0.0;
    double totalLatentHeat = 0.0;
    for (std::size_t index = 0U; index < count; ++index) {
        const auto& equation = *items[index].equation;
        const double mass = items[index].massKilograms;
        const auto [solidusKelvin, liquidusKelvin] =
            thermodynamics::solidusAndLiquidusTemperaturesKelvin(equation, clampedTargetPressure);
        const double bandWidth = liquidusKelvin - solidusKelvin;
        components[index] = PrecomputedPressureComponent{
            .equation = &equation,
            .massKilograms = mass,
            .compressionLogarithm = thermodynamics::compressionLogarithmAtPressure(equation, clampedTargetPressure),
            .solidusKelvin = solidusKelvin,
            .liquidusKelvin = liquidusKelvin,
            .latentSlopePerKelvin =
                bandWidth > 0.0 ? (mass * equation.latentHeatOfFusionJoulesPerKilogram / bandWidth) : 0.0,
            .meltingExpansionSlopePerKelvin = bandWidth > 0.0 ? (equation.meltingExpansionFraction / bandWidth) : 0.0,
        };
        breakpoints[2U * index] = solidusKelvin;
        breakpoints[2U * index + 1U] = liquidusKelvin;
        totalBaseHeatCapacity += mass * equation.specificHeatCapacityJoulesPerKilogramKelvin;
        totalLatentHeat += mass * equation.latentHeatOfFusionJoulesPerKilogram;
    }
    if (count > 1U) {
        thermodynamics::sortSmallDoubleValues(breakpoints);
    }

    std::size_t uniqueCount = 0U;
    for (double temperature : breakpoints) {
        if (uniqueCount == 0U || temperature > breakpoints[uniqueCount - 1U]) {
            breakpoints[uniqueCount++] = temperature;
        }
    }
    const std::span<const double> uniqueBreakpoints = breakpoints.subspan(0U, uniqueCount);
    const std::span<double> uniqueEnergies = breakpointEnergies.subspan(0U, uniqueCount);
    bool interiorEnergiesPopulated = false;

    const double isothermalVolume =
        evaluateVolumeAndEnergyDerivative(components, uniqueBreakpoints, uniqueEnergies, interiorEnergiesPopulated,
                                          totalBaseHeatCapacity, totalLatentHeat, previousInternalEnergyJoules)
            .first;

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

    double currentVolume = isothermalVolume;
    for (unsigned iteration = 0U; iteration < 16U; ++iteration) {
        const double candidateEnergy = evaluateEnergy(currentVolume);
        const auto [equationVolume, volumeEnergyDerivative] =
            evaluateVolumeAndEnergyDerivative(components, uniqueBreakpoints, uniqueEnergies, interiorEnergiesPopulated,
                                              totalBaseHeatCapacity, totalLatentHeat, candidateEnergy);
        const double residual = currentVolume - equationVolume;
        if (std::abs(residual) <= volumeTolerance) {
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
        const double newtonVolume = currentVolume - residual / slope;
        const double span = upperVolume - lowerVolume;
        const double margin = 0.02 * span;
        if (newtonVolume > lowerVolume + margin && newtonVolume < upperVolume - margin) {
            currentVolume = newtonVolume;
        } else {
            currentVolume = 0.5 * (lowerVolume + upperVolume);
        }
    }

    return {currentVolume, evaluateEnergy(currentVolume)};
}

} // namespace derivean::simulation::radialMechanics
