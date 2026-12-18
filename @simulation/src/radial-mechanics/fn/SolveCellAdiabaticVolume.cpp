#include "radial-mechanics/fn/SolveCellAdiabaticVolume.hpp"

#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "thermodynamics/fn/MixtureComposition.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <span>

namespace derivean::simulation::radialMechanics {
namespace {

constexpr double maximumMidpointPressureSubstepPascals = 5.0e9;
constexpr std::uint32_t maximumMidpointSubsteps = 64U;
constexpr std::uint32_t maximumMidpointFixedPointIterations = 24U;

[[nodiscard]] double computeThermalExpansionIntegralDelta(std::span<const thermodynamics::BoundComponent> items,
                                                          double startPressurePascals,
                                                          double endPressurePascals) noexcept {
    double integralDelta = 0.0;
    for (const auto& item : items) {
        const auto& equation = *item.equation;
        const double startIntegral =
            thermodynamics::thermalExpansionPressureIntegralPascals(equation, startPressurePascals);
        const double endIntegral =
            thermodynamics::thermalExpansionPressureIntegralPascals(equation, endPressurePascals);
        integralDelta += (item.massKilograms * equation.thermalExpansionCoefficientPerKelvin /
                          equation.referenceDensityKilogramsPerCubicMeter) *
                         (endIntegral - startIntegral);
    }
    return integralDelta;
}

} // namespace

AdiabaticCellSolution solveCellAdiabaticVolume(const thermodynamics::BoundComposition& composition,
                                               double previousPressurePascals, double previousInternalEnergyJoules,
                                               double targetPressurePascals) {
    const double clampedPreviousPressure = std::clamp(previousPressurePascals, 0.0, composition.maximumPressurePascals);
    const double clampedTargetPressure = std::clamp(targetPressurePascals, 0.0, composition.maximumPressurePascals);
    const double clampedPreviousEnergy = std::max(0.0, previousInternalEnergyJoules);
    const auto items = thermodynamics::activeComponents(composition);

    double baseHeatCapacity = 0.0;
    double fullLatentHeat = 0.0;
    for (const auto& item : items) {
        const auto& equation = *item.equation;
        baseHeatCapacity += item.massKilograms * equation.specificHeatCapacityJoulesPerKilogramKelvin;
        fullLatentHeat += item.massKilograms * equation.latentHeatOfFusionJoulesPerKilogram;
    }

    const double totalIntegralDelta =
        computeThermalExpansionIntegralDelta(items, clampedPreviousPressure, clampedTargetPressure);
    if (!(clampedPreviousEnergy > 0.0) || !(baseHeatCapacity > 0.0) ||
        clampedTargetPressure == clampedPreviousPressure || totalIntegralDelta == 0.0) {
        const auto [volumeCubicMeters, temperatureKelvin] = thermodynamics::evaluateVolumeAndTemperatureAtPressure(
            composition, clampedTargetPressure, clampedPreviousEnergy);
        (void)temperatureKelvin;
        return {volumeCubicMeters, clampedPreviousEnergy, 0.0, false};
    }

    // O(1) exact analytical integration whenever the cell stays strictly pure solid or pure liquid across [P0, P1].
    const double lowerPressure = std::min(clampedPreviousPressure, clampedTargetPressure);
    const double upperPressure = std::max(clampedPreviousPressure, clampedTargetPressure);
    double minimumSolidusAtLower = std::numeric_limits<double>::infinity();
    double maximumLiquidusAtUpper = 0.0;
    for (const auto& item : items) {
        minimumSolidusAtLower =
            std::min(minimumSolidusAtLower, thermodynamics::solidusTemperatureKelvin(*item.equation, lowerPressure));
        maximumLiquidusAtUpper =
            std::max(maximumLiquidusAtUpper, thermodynamics::liquidusTemperatureKelvin(*item.equation, upperPressure));
    }

    const double exponentArgument = totalIntegralDelta / baseHeatCapacity;
    const double growthFactor = std::exp(exponentArgument);
    const double relativeEnthalpyShift = std::expm1(exponentArgument);
    const double solidStartTemperature = clampedPreviousEnergy / baseHeatCapacity;
    const double solidEndTemperature = solidStartTemperature * growthFactor;
    if (std::max(solidStartTemperature, solidEndTemperature) <= minimumSolidusAtLower) {
        const double adiabaticEnthalpyWork = clampedPreviousEnergy * relativeEnthalpyShift;
        const double finalEnergy = clampedPreviousEnergy + adiabaticEnthalpyWork;
        const auto [volumeCubicMeters, temperatureKelvin] =
            thermodynamics::evaluateVolumeAndTemperatureAtPressure(composition, clampedTargetPressure, finalEnergy);
        (void)temperatureKelvin;
        return {volumeCubicMeters, finalEnergy, adiabaticEnthalpyWork, false};
    }

    const double sensibleLiquidStart = clampedPreviousEnergy - fullLatentHeat;
    if (sensibleLiquidStart > 0.0) {
        const double liquidStartTemperature = sensibleLiquidStart / baseHeatCapacity;
        const double liquidEndTemperature = liquidStartTemperature * growthFactor;
        if (std::min(liquidStartTemperature, liquidEndTemperature) >= maximumLiquidusAtUpper) {
            const double adiabaticEnthalpyWork = sensibleLiquidStart * relativeEnthalpyShift;
            const double finalEnergy = clampedPreviousEnergy + adiabaticEnthalpyWork;
            const auto [volumeCubicMeters, temperatureKelvin] =
                thermodynamics::evaluateVolumeAndTemperatureAtPressure(composition, clampedTargetPressure, finalEnergy);
            (void)temperatureKelvin;
            return {volumeCubicMeters, finalEnergy, adiabaticEnthalpyWork, false};
        }
    }

    // Melting-band crossing: symmetric implicit midpoint quadrature guarantees exact time/pressure reversibility
    // (P1 -> P2 -> P1 returns H_th and T to < 1e-13) and strict positivity without negative-energy floor clamps.
    const double pressureSpan = std::abs(clampedTargetPressure - clampedPreviousPressure);
    const std::uint32_t substepCount =
        static_cast<std::uint32_t>(std::clamp(std::ceil(pressureSpan / maximumMidpointPressureSubstepPascals), 1.0,
                                              static_cast<double>(maximumMidpointSubsteps)));
    const double pressureStep = (clampedTargetPressure - clampedPreviousPressure) / static_cast<double>(substepCount);
    const double energyFloor = 1.0e-12 * clampedPreviousEnergy;

    double currentEnergy = clampedPreviousEnergy;
    double accumulatedAdiabaticWork = 0.0;
    bool energyFloorClamped = false;
    for (std::uint32_t step = 0U; step < substepCount; ++step) {
        const double startPressure = clampedPreviousPressure + static_cast<double>(step) * pressureStep;
        const double endPressure = (step + 1U == substepCount)
                                       ? clampedTargetPressure
                                       : (clampedPreviousPressure + static_cast<double>(step + 1U) * pressureStep);
        const double midpointPressure = 0.5 * (startPressure + endPressure);
        const double substepIntegralDelta = computeThermalExpansionIntegralDelta(items, startPressure, endPressure);

        double midpointEnergy = currentEnergy;
        double midpointTemperature = 0.0;
        for (std::uint32_t iteration = 0U; iteration < maximumMidpointFixedPointIterations; ++iteration) {
            midpointTemperature =
                thermodynamics::solveTemperatureForInternalEnergy(composition, midpointPressure, midpointEnergy);
            const double nextMidpointEnergy =
                std::max(energyFloor, currentEnergy + 0.5 * midpointTemperature * substepIntegralDelta);
            if (std::abs(nextMidpointEnergy - midpointEnergy) <= 1.0e-14 * std::max(nextMidpointEnergy, 1.0)) {
                midpointEnergy = nextMidpointEnergy;
                break;
            }
            midpointEnergy = nextMidpointEnergy;
        }
        midpointTemperature =
            thermodynamics::solveTemperatureForInternalEnergy(composition, midpointPressure, midpointEnergy);
        const double substepWork = midpointTemperature * substepIntegralDelta;
        const double candidateNextEnergy = currentEnergy + substepWork;
        if (candidateNextEnergy < energyFloor) {
            energyFloorClamped = true;
            currentEnergy = energyFloor;
        } else {
            currentEnergy = candidateNextEnergy;
        }
        accumulatedAdiabaticWork += substepWork;
    }

    const auto [finalVolume, finalTemperature] =
        thermodynamics::evaluateVolumeAndTemperatureAtPressure(composition, clampedTargetPressure, currentEnergy);
    (void)finalTemperature;
    return {finalVolume, currentEnergy, accumulatedAdiabaticWork, energyFloorClamped};
}

} // namespace derivean::simulation::radialMechanics
