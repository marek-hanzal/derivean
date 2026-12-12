#pragma once

#include "formation/schema/PreImpactState.hpp"
#include "material-mcp/fn/BuildMaterialReadings.hpp"

#include <nlohmann/json.hpp>

namespace derivean::application {

[[nodiscard]] inline nlohmann::json buildPrecursorReadings(const simulation::formation::PrecursorBody& body) {
    return {
        {"massKilograms", body.massKilograms},
        {"radiusMeters", body.radiusMeters},
        {"silicateElementMassesKilograms", buildElementMassReadings(body.silicateElements)},
        {"metalElementMassesKilograms", buildElementMassReadings(body.metalElements)},
        {"selfGravitationalEnergyJoules", body.selfGravitationalEnergyJoules},
        {"coreRadiusMeters", body.mantle.radiusMeters},
        {"coreBoundaryPressurePascals", body.mantle.pressurePascals},
        {"mantleEntropyJoulesPerKilogramKelvin", body.mantleEntropyJoulesPerKilogramKelvin},
        {"mantleInternalEnergyJoules", body.mantle.internalEnergyJoules},
        {"coreEntropyJoulesPerKilogramKelvin", body.coreEntropyJoulesPerKilogramKelvin},
        {"coreInternalEnergyJoules", nullptr},
    };
}

[[nodiscard]] inline nlohmann::json buildPreImpactReadings(const simulation::formation::PreImpactState& history) {
    return {
        {"target", buildPrecursorReadings(history.target)},
        {"impactor", buildPrecursorReadings(history.impactor)},
        {"angleRadians", history.angleRadians},
        {"relativeSpeedMetersPerSecond", history.relativeSpeedMetersPerSecond},
        {"kineticEnergyJoules", history.kineticEnergyJoules},
        {"mutualPotentialEnergyJoules", history.mutualPotentialEnergyJoules},
        {"orbitalAngularMomentumKilogramMetersSquaredPerSecond",
         history.orbitalAngularMomentumKilogramMetersSquaredPerSecond},
        {"mechanicalEnergyJoules", history.mechanicalEnergyJoules},
    };
}

} // namespace derivean::application
