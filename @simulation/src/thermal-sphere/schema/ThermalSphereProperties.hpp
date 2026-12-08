#pragma once

namespace derivean::simulation::thermalSphere {

struct ThermalSphereProperties {
    double radiusMeters;
    double densityKilogramsPerCubicMeter;
    double specificHeatCapacityJoulesPerKilogramKelvin;
    double initialTemperatureKelvin;
    double emissivity;
};

} // namespace derivean::simulation::thermalSphere
