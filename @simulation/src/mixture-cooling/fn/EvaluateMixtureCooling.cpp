#include "mixture-cooling/fn/EvaluateMixtureCooling.hpp"

#include "material-enthalpy/fn/ComputeMaterialEnthalpy.hpp"

#include <algorithm>
#include <cmath>
#include <array>

namespace derivean::simulation::mixtureCooling {

namespace {

using namespace materialEnthalpy;

[[nodiscard]] double mixtureEnthalpy(
    std::span<const MixtureConstituent> constituents,
    double temperatureKelvin,
    double referenceTemperatureKelvin,
    double isothermalMeltFraction
) noexcept {
    double enthalpy = 0.0;
    for (const auto& constituent : constituents) {
        const auto& material = constituent.enthalpy;
        const double meltFraction = equilibriumMeltFraction(material, temperatureKelvin, isothermalMeltFraction);
        enthalpy += constituent.massKilograms * (computeMaterialSensibleEnthalpyJoulesPerKilogram(
            material, temperatureKelvin, referenceTemperatureKelvin) +
            computeMaterialLatentEnthalpyJoulesPerKilogram(material, meltFraction));
    }
    return enthalpy;
}

[[nodiscard]] bool hasValidConstituents(
    std::span<const MixtureConstituent> constituents, double minimumKelvin, double maximumKelvin
) noexcept {
    return !constituents.empty() && std::ranges::all_of(constituents, [&](const MixtureConstituent& constituent) {
        const auto& material = constituent.enthalpy;
        return std::isfinite(constituent.massKilograms) && constituent.massKilograms > 0.0 &&
            std::isfinite(material.solidSpecificHeatJoulesPerKilogramKelvin) && material.solidSpecificHeatJoulesPerKilogramKelvin > 0.0 &&
            std::isfinite(material.liquidSpecificHeatJoulesPerKilogramKelvin) && material.liquidSpecificHeatJoulesPerKilogramKelvin > 0.0 &&
            minimumKelvin <= material.fusion.solidusKelvin && material.fusion.solidusKelvin <= material.fusion.liquidusKelvin &&
            material.fusion.liquidusKelvin <= maximumKelvin && std::isfinite(material.fusion.fusionEnthalpyJoulesPerKilogram) &&
            material.fusion.fusionEnthalpyJoulesPerKilogram >= 0.0;
    });
}

[[nodiscard]] MixtureCoolingState makeReadings(
    std::span<const MixtureConstituent> constituents,
    double temperatureKelvin,
    double referenceTemperatureKelvin,
    double isothermalMeltFraction,
    double initialTemperatureKelvin,
    double initialEnthalpyJoules,
    double removedHeatJoules
) {
    MixtureCoolingState state{
        .temperatureKelvin = temperatureKelvin,
        .heatRemovedJoules = removedHeatJoules,
        .initialEnthalpyJoules = initialEnthalpyJoules,
    };
    state.constituents.reserve(constituents.size());
    for (const auto& constituent : constituents) {
        const auto& material = constituent.enthalpy;
        const double meltFraction = equilibriumMeltFraction(material, temperatureKelvin, isothermalMeltFraction);
        const double latentReleased = constituent.massKilograms *
            computeMaterialLatentEnthalpyJoulesPerKilogram(material, 1.0 - meltFraction);
        const double initialSensible = computeMaterialSensibleEnthalpyJoulesPerKilogram(
            material, initialTemperatureKelvin, referenceTemperatureKelvin);
        const double remainingSensible = computeMaterialSensibleEnthalpyJoulesPerKilogram(
            material, temperatureKelvin, referenceTemperatureKelvin);
        state.sensibleHeatRemovedJoules += constituent.massKilograms * (initialSensible - remainingSensible);
        state.latentHeatReleasedJoules += latentReleased;
        state.remainingEnthalpyJoules += constituent.massKilograms * (remainingSensible +
            computeMaterialLatentEnthalpyJoulesPerKilogram(material, meltFraction));
        state.constituents.push_back({constituent.massKilograms, meltFraction, latentReleased});
    }
    return state;
}

} // namespace

std::optional<MixtureCoolingState> evaluateMixtureCooling(
    std::span<const MixtureConstituent> constituents,
    double initialTemperatureKelvin,
    double referenceTemperatureKelvin,
    double requestedHeatRemovalJoules
) {
    if (!std::isfinite(initialTemperatureKelvin) || !std::isfinite(referenceTemperatureKelvin) ||
        !(initialTemperatureKelvin > referenceTemperatureKelvin) || referenceTemperatureKelvin < 0.0 ||
        !std::isfinite(requestedHeatRemovalJoules) || requestedHeatRemovalJoules < 0.0 ||
        !hasValidConstituents(constituents, referenceTemperatureKelvin, initialTemperatureKelvin)) {
        return std::nullopt;
    }
    const double initialEnthalpy = mixtureEnthalpy(constituents, initialTemperatureKelvin, referenceTemperatureKelvin, 1.0);
    if (!std::isfinite(initialEnthalpy)) {
        return std::nullopt;
    }
    const double removedHeat = std::min(requestedHeatRemovalJoules, initialEnthalpy);
    if (removedHeat == 0.0 || removedHeat == initialEnthalpy) {
        const bool atStart = removedHeat == 0.0;
        return makeReadings(constituents, atStart ? initialTemperatureKelvin : referenceTemperatureKelvin,
            referenceTemperatureKelvin, atStart ? 1.0 : 0.0, initialTemperatureKelvin, initialEnthalpy, removedHeat);
    }
    const double targetEnthalpy = initialEnthalpy - removedHeat;
    double lowerKelvin = referenceTemperatureKelvin;
    double upperKelvin = initialTemperatureKelvin;
    double lowerEnthalpy = 0.0;
    double upperEnthalpy = initialEnthalpy;
    // All enthalpy branches are linear between the solidus and liquidus thresholds.
    // Find the two closest thresholds around the target, including any isothermal interval.
    for (const auto& constituent : constituents) {
        const auto& fusion = constituent.enthalpy.fusion;
        for (double threshold : std::array{fusion.solidusKelvin, fusion.liquidusKelvin}) {
            const double solidSide = mixtureEnthalpy(constituents, threshold, referenceTemperatureKelvin, 0.0);
            const double liquidSide = mixtureEnthalpy(constituents, threshold, referenceTemperatureKelvin, 1.0);
            if (targetEnthalpy >= solidSide && targetEnthalpy <= liquidSide) {
                // Constituents with the same isothermal transition share the plateau progress.
                const double meltFraction = solidSide == liquidSide ? 0.0 :
                    (targetEnthalpy - solidSide) / (liquidSide - solidSide);
                return makeReadings(constituents, threshold, referenceTemperatureKelvin, meltFraction,
                    initialTemperatureKelvin, initialEnthalpy, removedHeat);
            }
            if (liquidSide < targetEnthalpy && threshold >= lowerKelvin) {
                lowerKelvin = threshold;
                lowerEnthalpy = liquidSide;
            }
            if (solidSide > targetEnthalpy && threshold <= upperKelvin) {
                upperKelvin = threshold;
                upperEnthalpy = solidSide;
            }
        }
    }
    const double progress = (targetEnthalpy - lowerEnthalpy) / (upperEnthalpy - lowerEnthalpy);
    const double temperature = std::lerp(lowerKelvin, upperKelvin, progress);
    const double isothermalMeltFraction = temperature == lowerKelvin ? 1.0 : 0.0;
    return makeReadings(constituents, temperature, referenceTemperatureKelvin, isothermalMeltFraction,
        initialTemperatureKelvin, initialEnthalpy, removedHeat);
}

} // namespace derivean::simulation::mixtureCooling
