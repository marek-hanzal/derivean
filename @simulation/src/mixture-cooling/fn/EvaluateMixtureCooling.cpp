#include "mixture-cooling/fn/EvaluateMixtureCooling.hpp"

#include "mixture-cooling/fn/ComputeMixtureEnthalpy.hpp"
#include "mixture-cooling/fn/EquilibrateMixtureEnthalpy.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::mixtureCooling {

namespace {

using namespace materialEnthalpy;

[[nodiscard]] MixtureCoolingState makeReadings(std::span<const MixtureConstituent> constituents,
                                               double temperatureKelvin, double referenceTemperatureKelvin,
                                               double isothermalMeltFraction, double initialTemperatureKelvin,
                                               double initialEnthalpyJoules, double removedHeatJoules) {
    MixtureCoolingState state{
        .temperatureKelvin = temperatureKelvin,
        .heatRemovedJoules = removedHeatJoules,
        .initialEnthalpyJoules = initialEnthalpyJoules,
    };
    state.constituents.reserve(constituents.size());
    for (const auto& constituent : constituents) {
        const auto& material = constituent.enthalpy;
        const double meltFraction = equilibriumMeltFraction(material, temperatureKelvin, isothermalMeltFraction);
        const double latentReleased =
            constituent.massKilograms * computeMaterialLatentEnthalpyJoulesPerKilogram(material, 1.0 - meltFraction);
        const double initialSensible = computeMaterialSensibleEnthalpyJoulesPerKilogram(
            material, initialTemperatureKelvin, referenceTemperatureKelvin);
        const double remainingSensible =
            computeMaterialSensibleEnthalpyJoulesPerKilogram(material, temperatureKelvin, referenceTemperatureKelvin);
        state.sensibleHeatRemovedJoules += constituent.massKilograms * (initialSensible - remainingSensible);
        state.latentHeatReleasedJoules += latentReleased;
        state.remainingEnthalpyJoules +=
            constituent.massKilograms *
            (remainingSensible + computeMaterialLatentEnthalpyJoulesPerKilogram(material, meltFraction));
        state.constituents.push_back({constituent.massKilograms, meltFraction, latentReleased});
    }
    return state;
}

} // namespace

std::optional<MixtureCoolingState> evaluateMixtureCooling(std::span<const MixtureConstituent> constituents,
                                                          double initialTemperatureKelvin,
                                                          double referenceTemperatureKelvin,
                                                          double requestedHeatRemovalJoules) {
    if (!std::isfinite(initialTemperatureKelvin) || !(initialTemperatureKelvin > referenceTemperatureKelvin) ||
        !std::isfinite(requestedHeatRemovalJoules) || requestedHeatRemovalJoules < 0.0 ||
        !std::ranges::all_of(
            constituents,
            [&](const MixtureConstituent& constituent) {
                return constituent.enthalpy.fusion.liquidusKelvin <= initialTemperatureKelvin;
            }) ||
        !equilibrateMixtureEnthalpy(constituents, referenceTemperatureKelvin, 0.0)) {
        return std::nullopt;
    }
    const double initialEnthalpy =
        computeMixtureEnthalpyJoules(constituents, {initialTemperatureKelvin, 1.0}, referenceTemperatureKelvin);
    const double removedHeat = std::min(requestedHeatRemovalJoules, initialEnthalpy);
    const auto equilibrium =
        equilibrateMixtureEnthalpy(constituents, referenceTemperatureKelvin, initialEnthalpy - removedHeat);
    if (!equilibrium) {
        return std::nullopt;
    }
    // The initial temperature is an input. Preserve its exact endpoint before any heat is withdrawn.
    const auto confirmed = removedHeat == 0.0 ? MixtureEquilibrium{initialTemperatureKelvin, 1.0} : *equilibrium;
    return makeReadings(constituents, confirmed.temperatureKelvin, referenceTemperatureKelvin,
                        confirmed.isothermalMeltFraction, initialTemperatureKelvin, initialEnthalpy, removedHeat);
}

} // namespace derivean::simulation::mixtureCooling
