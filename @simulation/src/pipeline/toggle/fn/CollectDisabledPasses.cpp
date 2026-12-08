#include "pipeline/toggle/fn/CollectDisabledPasses.hpp"


#include <algorithm>

namespace derivean::simulation::pipeline {

namespace {

bool containsIdentifier(
    std::span<const SimulationPassSpecification> passSpecifications, std::string_view identifier
) noexcept {
    return std::ranges::any_of(passSpecifications, [&](const SimulationPassSpecification& specification) {
        return specification.identifier == identifier;
    });
}

} // namespace

std::vector<std::string_view> collectDisabledProcessesForPlanetStep(
    const SimulationPlanToggleState& toggleState,
    std::span<const SimulationPassSpecification> passSpecifications
) {
    std::vector<std::string_view> disabledIdentifiers;
    disabledIdentifiers.reserve(7U);
    if (!toggleState.enableTwoLayerMantleConvection && containsIdentifier(passSpecifications, "planet_mantle_lateral_diffusion")) {
        disabledIdentifiers.push_back("planet_mantle_lateral_diffusion");
    }
    if (!toggleState.enableRadiativeCoolingToSpace && containsIdentifier(passSpecifications, "planet_radiative_cooling")) {
        disabledIdentifiers.push_back("planet_radiative_cooling");
    }
    if (!toggleState.enableSolarInsolation && containsIdentifier(passSpecifications, "planet_solar_insolation")) {
        disabledIdentifiers.push_back("planet_solar_insolation");
    }
    if (!toggleState.enableRadiogenicDecay && containsIdentifier(passSpecifications, "planet_radiogenic_heating")) {
        disabledIdentifiers.push_back("planet_radiogenic_heating");
    }
    if (!toggleState.enableInteriorGeothermalHeat && containsIdentifier(passSpecifications, "planet_interior_geothermal")) {
        disabledIdentifiers.push_back("planet_interior_geothermal");
    }
    if (!toggleState.enableCoriolisForce && containsIdentifier(passSpecifications, "planet_coriolis_rotation")) {
        disabledIdentifiers.push_back("planet_coriolis_rotation");
    }
    if (!toggleState.enableDifferentiationAndIsostasy &&
        containsIdentifier(passSpecifications, "planet_crustal_differentiation_and_isostasy")) {
        disabledIdentifiers.push_back("planet_crustal_differentiation_and_isostasy");
    }
    return disabledIdentifiers;
}

std::vector<std::string_view> collectDisabledProcessesForPlanetRadiativeJump(
    const SimulationPlanToggleState& toggleState,
    std::span<const SimulationPassSpecification> passSpecifications
) {
    std::vector<std::string_view> disabledIdentifiers;
    disabledIdentifiers.reserve(6U);
    if (!toggleState.enableTwoLayerMantleConvection &&
        containsIdentifier(passSpecifications, "planet_radiative_jump_mantle_lateral_diffusion")) {
        disabledIdentifiers.push_back("planet_radiative_jump_mantle_lateral_diffusion");
    }
    if (!toggleState.enableRadiativeCoolingToSpace && containsIdentifier(passSpecifications, "radiative_cooling_jump")) {
        disabledIdentifiers.push_back("radiative_cooling_jump");
    }
    if (!toggleState.enableSolarInsolation && containsIdentifier(passSpecifications, "solar_insolation_jump")) {
        disabledIdentifiers.push_back("solar_insolation_jump");
    }
    if (!toggleState.enableRadiogenicDecay && containsIdentifier(passSpecifications, "planet_radiative_jump_radiogenic_heating")) {
        disabledIdentifiers.push_back("planet_radiative_jump_radiogenic_heating");
    }
    if (!toggleState.enableInteriorGeothermalHeat && containsIdentifier(passSpecifications, "planet_interior_geothermal")) {
        disabledIdentifiers.push_back("planet_interior_geothermal");
    }
    if (!toggleState.enableDifferentiationAndIsostasy &&
        containsIdentifier(passSpecifications, "planet_radiative_jump_differentiation_and_isostasy")) {
        disabledIdentifiers.push_back("planet_radiative_jump_differentiation_and_isostasy");
    }
    return disabledIdentifiers;
}

std::vector<std::string_view> collectDisabledProcessesForSurface(
    const SimulationPlanToggleState& toggleState,
    std::span<const SimulationPassSpecification> passSpecifications
) {
    std::vector<std::string_view> disabledIdentifiers;
    disabledIdentifiers.reserve(5U);
    if (!toggleState.enableCoriolisForce && containsIdentifier(passSpecifications, "surface_coriolis_rotation")) {
        disabledIdentifiers.push_back("surface_coriolis_rotation");
    }
    if (!toggleState.enableRadiativeCoolingToSpace && containsIdentifier(passSpecifications, "surface_radiative_cooling")) {
        disabledIdentifiers.push_back("surface_radiative_cooling");
    }
    if (!toggleState.enableSolarInsolation && containsIdentifier(passSpecifications, "surface_solar_insolation")) {
        disabledIdentifiers.push_back("surface_solar_insolation");
    }
    if (!toggleState.enableInteriorGeothermalHeat && containsIdentifier(passSpecifications, "surface_interior_geothermal")) {
        disabledIdentifiers.push_back("surface_interior_geothermal");
    }
    if (!toggleState.enableInteriorGeothermalHeat && containsIdentifier(passSpecifications, "surface_anchor_interior_step")) {
        disabledIdentifiers.push_back("surface_anchor_interior_step");
    }
    return disabledIdentifiers;
}

} // namespace derivean::simulation::pipeline
