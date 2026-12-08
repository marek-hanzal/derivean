#pragma once

namespace derivean::simulation::radialCooling {

struct InteriorTemperatureReadings {
    double observationDepthMeters;
    double sampledTemperatureKelvin;
    double centerTemperatureKelvin;
};

} // namespace derivean::simulation::radialCooling
