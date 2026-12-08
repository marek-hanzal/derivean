#pragma once

namespace derivean::simulation::radialCooling {

struct InteriorTemperatureReadings {
    double observationDepthMeters;
    double sampledTemperatureKelvin;
    double centerTemperatureKelvin;
    double meanTemperatureKelvin;
};

} // namespace derivean::simulation::radialCooling
