#include "pipeline/fn/CompileProductionSimulationPlan.hpp"


#include "interior/mantle/fn/MantleThermalProperties.hpp"

namespace derivean::simulation::pipeline {

SimulationPlanToggleState extractSimulationPlanToggleState(
    const planet::PlanetConfiguration& configuration
) noexcept {
    const auto& interiorConfiguration = configuration.interiorConfiguration;
    const auto& astronomyConfiguration = configuration.astronomyConfiguration;
    SimulationPlanToggleState toggleState{};
    toggleState.enableRadiativeCoolingToSpace = configuration.enableRadiativeCoolingToSpace;
    // Solar heating (#143) and mantle radiogenic decay (#166) operate independently of longwave cooling and geothermal exchange.
    toggleState.enableSolarInsolation = astronomyConfiguration.enableSolarInsolation;
    toggleState.enableCoriolisForce = astronomyConfiguration.enableCoriolisForce;
    toggleState.enableInteriorGeothermalHeat = interiorConfiguration.enableInteriorGeothermalHeat;
    toggleState.enableRadiogenicDecay = interiorConfiguration.enableRadiogenicDecay;
    toggleState.enableCrustalGrowth =
        interiorConfiguration.enableInteriorGeothermalHeat && interiorConfiguration.enableCrustalGrowth;
    toggleState.enableMantleConvectionAndPlumes =
        interiorConfiguration.enableInteriorGeothermalHeat && interiorConfiguration.enableMantleConvectionAndPlumes;
    toggleState.enableTwoLayerMantleConvection =
        interiorConfiguration.enableInteriorGeothermalHeat &&
        interior::isTwoLayerMantleConvectionActive(interiorConfiguration);
    toggleState.enableDifferentiationAndIsostasy =
        interiorConfiguration.enableInteriorGeothermalHeat && interiorConfiguration.enableDifferentiationAndIsostasy;
    toggleState.enablePlanetaryAtmosphere = configuration.physicsToggles.enablePlanetaryAtmosphere;
    toggleState.enableAtmosphericDynamics =
        configuration.physicsToggles.enablePlanetaryAtmosphere &&
        configuration.atmosphereConfiguration.enableAtmosphericDynamics;
    toggleState.enableAtmosphericTracerTransport =
        configuration.physicsToggles.enablePlanetaryAtmosphere &&
        configuration.atmosphereConfiguration.enableAtmosphericTracerTransport;
    return toggleState;
}

} // namespace derivean::simulation::pipeline
