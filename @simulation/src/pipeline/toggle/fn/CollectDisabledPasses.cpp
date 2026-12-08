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
    disabledIdentifiers.reserve(13U);
    if (!toggleState.enableTwoLayerMantleConvection && containsIdentifier(passSpecifications, "planet_mantle_lateral_diffusion")) {
        disabledIdentifiers.push_back("planet_mantle_lateral_diffusion");
    }
    if (!toggleState.enableRadiativeCoolingToSpace && containsIdentifier(passSpecifications, "planet_radiative_cooling")) {
        disabledIdentifiers.push_back("planet_radiative_cooling");
    }
    if (!toggleState.enableSolarInsolation && containsIdentifier(passSpecifications, "planet_solar_insolation")) {
        disabledIdentifiers.push_back("planet_solar_insolation");
    }
    if (!toggleState.enablePlanetaryAtmosphere && containsIdentifier(passSpecifications, "planet_atmosphere_radiation")) {
        disabledIdentifiers.push_back("planet_atmosphere_radiation");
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
    if (!toggleState.enableAtmosphericDynamics &&
        containsIdentifier(passSpecifications, "planet_atmosphere_edge_flux")) {
        disabledIdentifiers.push_back("planet_atmosphere_edge_flux");
    }
    const bool enableHorizontalTracerAdvection =
        toggleState.enableAtmosphericDynamics && toggleState.enableAtmosphericTracerTransport;
    if (!enableHorizontalTracerAdvection &&
        containsIdentifier(passSpecifications, "planet_atmosphere_tracer_edge_flux")) {
        disabledIdentifiers.push_back("planet_atmosphere_tracer_edge_flux");
    }
    if (!enableHorizontalTracerAdvection &&
        containsIdentifier(passSpecifications, "planet_atmosphere_tracer_limiter")) {
        disabledIdentifiers.push_back("planet_atmosphere_tracer_limiter");
    }
    if (!toggleState.enableAtmosphericTracerTransport &&
        containsIdentifier(passSpecifications, "planet_atmosphere_tracer_cell_update")) {
        disabledIdentifiers.push_back("planet_atmosphere_tracer_cell_update");
    }
    if (!toggleState.enableAtmosphericDynamics &&
        containsIdentifier(passSpecifications, "planet_atmosphere_cell_update")) {
        disabledIdentifiers.push_back("planet_atmosphere_cell_update");
    }
    return disabledIdentifiers;
}

std::vector<std::string_view> collectDisabledProcessesForPlanetRadiativeJump(
    const SimulationPlanToggleState& toggleState,
    std::span<const SimulationPassSpecification> passSpecifications
) {
    std::vector<std::string_view> disabledIdentifiers;
    disabledIdentifiers.reserve(8U);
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
    if (!toggleState.enablePlanetaryAtmosphere &&
        containsIdentifier(passSpecifications, "planet_radiative_jump_atmosphere_radiation")) {
        disabledIdentifiers.push_back("planet_radiative_jump_atmosphere_radiation");
    }
    if (!toggleState.enableAtmosphericTracerTransport &&
        containsIdentifier(passSpecifications, "planet_radiative_jump_atmosphere_tracer")) {
        disabledIdentifiers.push_back("planet_radiative_jump_atmosphere_tracer");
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

} // namespace derivean::simulation::pipeline
