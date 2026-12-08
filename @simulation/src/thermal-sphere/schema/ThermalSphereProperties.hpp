#pragma once

namespace derivean::simulation::thermalSphere {

struct ThermalSphereProperties {
    double radiusMeters;
    double densityKilogramsPerCubicMeter;
    double specificHeatCapacityJoulesPerKilogramKelvin;
    double initialTemperatureKelvin;
    double emissivity;
    double thermalConductivityWattsPerMeterKelvin = 0.0;
};

} // namespace derivean::simulation::thermalSphere
