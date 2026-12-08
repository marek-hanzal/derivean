#pragma once

namespace derivean::simulation::radialCooling {

struct InteriorTemperatureReadings {
    double observationDepthMeters;
    double sampledTemperatureKelvin;
    double centerTemperatureKelvin;
    double meanTemperatureKelvin;
    double sampledMeltFraction;
    double solidSurfaceDepthMeters;
};

} // namespace derivean::simulation::radialCooling
