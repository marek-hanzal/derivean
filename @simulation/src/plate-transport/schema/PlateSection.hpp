#pragma once

#include "silicate-strength/schema/SilicateStrength.hpp"

namespace derivean::simulation::planet {

struct PlateSection {
    SilicateStrength strength;
    double thicknessMeters{};
    double volumeCubicMeters{};
    double viscosityPascalSeconds{};
    double sampledAreaSquareMeters{};
    double fracturedThicknessFraction{};
};

} // namespace derivean::simulation::planet
