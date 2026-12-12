#pragma once

#include "interior/schema/MantleShell.hpp"

#include <vector>

namespace derivean::simulation::interior {

struct MantleProfile {
    double referencePotentialTemperatureKelvin = 0.0;
    std::vector<MantleShell> shells;
};

} // namespace derivean::simulation::interior
