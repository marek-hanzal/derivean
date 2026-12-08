#include "AblationExperimentRunner.hpp"

namespace derivean::application::tool {

bool applyNamedPhysicsToggle(
    simulation::planet::PlanetConfiguration& configuration,
    std::string_view toggleName,
    bool enabled
) noexcept {
    if (toggleName == "enableRadiativeCoolingToSpace") {
        configuration.enableRadiativeCoolingToSpace = enabled;
        return true;
    }
    if (toggleName == "enableSolarInsolation") {
        configuration.astronomyConfiguration.enableSolarInsolation = enabled;
        return true;
    }
    if (toggleName == "enableTidalSpinEvolution") {
        configuration.astronomyConfiguration.enableTidalSpinEvolution = enabled;
        return true;
    }
    if (toggleName == "enableInteriorGeothermalHeat") {
        configuration.interiorConfiguration.enableInteriorGeothermalHeat = enabled;
        configuration.physicsToggles.enableCoolingAndConductiveCrust = enabled;
        return true;
    }
    if (toggleName == "enableRadiogenicDecay") {
        configuration.interiorConfiguration.enableRadiogenicDecay = enabled;
        return true;
    }
    if (toggleName == "enableCrustalGrowth") {
        configuration.interiorConfiguration.enableCrustalGrowth = enabled;
        return true;
    }
    if (toggleName == "enableTwoLayerRayleighBenard" ||
        toggleName == "enableMantleConvectionAndPlumes") {
        configuration.interiorConfiguration.enableMantleConvectionAndPlumes = enabled;
        configuration.physicsToggles.enableMantleConvectionAndPlumes = enabled;
        return true;
    }
    if (toggleName == "enableDifferentiationAndIsostasy") {
        configuration.interiorConfiguration.enableDifferentiationAndIsostasy = enabled;
        configuration.physicsToggles.enableDifferentiationAndIsostasy = enabled;
        return true;
    }
    return false;
}

bool parseToggleAssignmentToken(
    std::string_view token,
    PhysicsToggleOverride& outputOverride
) {
    const std::size_t equalsIndex = token.find('=');
    if (equalsIndex == std::string_view::npos || equalsIndex == 0U || equalsIndex + 1U >= token.size()) {
        return false;
    }
    const std::string_view toggleName = token.substr(0U, equalsIndex);
    const std::string_view valueText = token.substr(equalsIndex + 1U);
    bool enabled = false;
    if (valueText == "1" || valueText == "true") {
        enabled = true;
    } else if (valueText == "0" || valueText == "false") {
        enabled = false;
    } else {
        return false;
    }
    simulation::planet::PlanetConfiguration validationConfiguration{};
    if (!applyNamedPhysicsToggle(validationConfiguration, toggleName, enabled)) {
        return false;
    }
    outputOverride.toggleName = std::string(toggleName);
    outputOverride.enabled = enabled;
    return true;
}

} // namespace derivean::application::tool
