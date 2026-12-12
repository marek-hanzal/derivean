#pragma once

#include "chemistry/schema/ElementMasses.hpp"

namespace derivean::simulation::interior {

struct LiquidCore {
    chemistry::ElementMasses elements;
    double radiusMeters;
    double boundaryPressurePascals;
    double boundaryTemperatureKelvin;
};

} // namespace derivean::simulation::interior
