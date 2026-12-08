#pragma once

#include "phase-change/schema/PhaseChangeProperties.hpp"

namespace derivean::simulation::thermalSphere {

struct ThermalSphereProperties {
    double radiusMeters;
    double densityKilogramsPerCubicMeter;
    double specificHeatCapacityJoulesPerKilogramKelvin;
    double initialTemperatureKelvin;
    double emissivity;
    double thermalConductivityWattsPerMeterKelvin;
    phaseChange::PhaseChangeProperties phaseChange;
};

} // namespace derivean::simulation::thermalSphere
