#pragma once

#include "phase-change/schema/PhaseChangeProperties.hpp"
#include "thermal-convection/schema/ThermalConvectionProperties.hpp"

#include <optional>

namespace derivean::simulation::thermalSphere {

struct ThermalSphereProperties {
    double radiusMeters;
    double densityKilogramsPerCubicMeter;
    double specificHeatCapacityJoulesPerKilogramKelvin;
    double initialTemperatureKelvin;
    double emissivity;
    double thermalConductivityWattsPerMeterKelvin;
    phaseChange::PhaseChangeProperties phaseChange;
    std::optional<thermalConvection::ThermalConvectionProperties> convection;
};

} // namespace derivean::simulation::thermalSphere
