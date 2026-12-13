#pragma once

#include "silicate-equilibrium/fn/OxideBalance.hpp"
#include "silicate-equilibrium/fn/ThermalProperties.hpp"

#include <nlohmann/json.hpp>

namespace derivean::simulation::planet {

inline nlohmann::json describeOxideBalance(const silicate::OxideBalance& balance) {
    const auto& state = balance.condensed;
    auto phases = nlohmann::json::array();
    auto remaining = nlohmann::json::object();
    for (std::size_t index = 0; index < chemistry::elementCount; ++index) {
        remaining[chemistry::elementNames[index]] = balance.unassignedKilograms[index];
    }
    for (const auto& phase : state.phases) {
        auto elements = nlohmann::json::object();
        for (const auto element : {chemistry::oxygen, chemistry::magnesium, chemistry::iron, chemistry::silicon}) {
            elements[chemistry::elementNames[element]] = phase.elementMassesKilograms[element];
        }
        phases.push_back({{"name", silicate::phaseNames.at(phase.phase)},
                          {"elementMassesKilograms", std::move(elements)},
                          {"massKilograms", phase.massKilograms},
                          {"massFraction", phase.massFraction},
                          {"volumeCubicMeters", phase.volumeCubicMeters},
                          {"volumeFraction", phase.volumeFraction},
                          {"internalEnergyJoules", phase.internalEnergyJoules},
                          {"enthalpyJoules", phase.enthalpyJoules}});
    }
    nlohmann::json response;
    if (const auto thermal = silicate::thermalProperties(state)) {
        response = {
            {"isobaricHeatCapacityJoulesPerKilogramKelvin", thermal->isobaricHeatCapacityJoulesPerKilogramKelvin},
            {"isochoricHeatCapacityJoulesPerKilogramKelvin", thermal->isochoricHeatCapacityJoulesPerKilogramKelvin},
            {"thermalExpansionPerKelvin", thermal->expansionPerKelvin},
            {"isothermalCompressibilityPerPascal", thermal->isothermalCompressibilityPerPascal}};
    }
    return {{"basis", "condensed-MgO-FeO-SiO2-at-dry-profile-conditions"},
            {"extrapolatedMagnesiaMeltingCurve", balance.extrapolatedMagnesiaMeltingCurve},
            {"extrapolatedFerrousOxideMeltingCurve", balance.extrapolatedFerrousOxideMeltingCurve},
            {"equilibriumResponse", std::move(response)},
            {"energyReference", "formation-from-elements-298.15-K-1-bar"},
            {"pressurePascals", state.pressurePascals},
            {"temperatureKelvin", state.temperatureKelvin},
            {"coveredMassFraction", balance.coveredMassFraction},
            {"unassignedElementMassesKilograms", std::move(remaining)},
            {"vaporMassFraction", nullptr},
            {"liquidFractionOfCoveredMass", balance.liquidMassFraction},
            {"massKilograms", state.massKilograms},
            {"volumeCubicMeters", state.volumeCubicMeters},
            {"densityKilogramsPerCubicMeter", state.massKilograms / state.volumeCubicMeters},
            {"internalEnergyJoules", state.internalEnergyJoules},
            {"enthalpyJoules", state.enthalpyJoules},
            {"gibbsJoules", state.gibbsJoules},
            {"phases", std::move(phases)}};
}

} // namespace derivean::simulation::planet
