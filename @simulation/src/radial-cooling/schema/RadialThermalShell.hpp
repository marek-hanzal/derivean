#pragma once

namespace derivean::simulation::radialCooling {

struct RadialThermalShell {
    double midpointDepthMeters;
    double heatCapacityJoulesPerSquareMeterKelvin;
    double inwardConductanceWattsPerSquareMeterKelvin;
    double temperatureDropKelvin = 0.0;
    double unforcedDropKelvin = 0.0;
    double outwardWeight = 0.0;
};

} // namespace derivean::simulation::radialCooling
