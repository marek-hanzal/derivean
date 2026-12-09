#pragma once

#include "thermal-sphere/schema/ThermalSphereProperties.hpp"

namespace derivean::simulation::thermalColumnPair {

struct ThermalColumnPairConfiguration {
    thermalSphere::ThermalSphereProperties materialReference;
    double cellSideMeters;
    double firstInitialTemperatureKelvin;
    double secondInitialTemperatureKelvin;
    double maximumStepSeconds;
};

} // namespace derivean::simulation::thermalColumnPair
