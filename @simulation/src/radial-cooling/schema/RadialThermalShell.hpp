#pragma once

namespace derivean::simulation::radialCooling {

struct RadialThermalShell {
    double midpointDepthMeters;
    double heatCapacityJoulesPerSquareMeterKelvin;
    double inwardConductanceWattsPerSquareMeterKelvin = 0.0;
    double inwardBoundaryDepthMeters = 0.0;
    double inwardConvectiveConductanceWattsPerSquareMeterKelvin = 0.0;
    double temperatureDropKelvin = 0.0;
    double previousTemperatureDropKelvin = 0.0;
    double previousLatentLossEquivalentKelvin = 0.0;
    double latentCapacityRatio = 0.0;
    double laggedCorrectionKelvin = 0.0;
    double inverseDiagonal = 0.0;
    double inwardWeight = 0.0;
    double unforcedDropKelvin = 0.0;
    double outwardWeight = 0.0;
};

} // namespace derivean::simulation::radialCooling
