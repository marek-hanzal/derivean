#pragma once

namespace derivean::simulation::pipeline {

// Compact toggle signature governing active processes in the compiled production pass plans.
struct SimulationPlanToggleState {
    bool enableRadiativeCoolingToSpace = true;
    bool enableSolarInsolation = true;
    bool enableCoriolisForce = true;
    bool enableInteriorGeothermalHeat = true;
    bool enableRadiogenicDecay = true;
    bool enableCrustalGrowth = true;
    bool enableMantleConvectionAndPlumes = true;
    bool enableTwoLayerMantleConvection = true;
    bool enableDifferentiationAndIsostasy = true;
    bool enablePlanetaryAtmosphere = false;
    bool enableAtmosphericDynamics = false;
    bool enableAtmosphericTracerTransport = false;

    constexpr bool operator==(const SimulationPlanToggleState&) const noexcept = default;
};

} // namespace derivean::simulation::pipeline
