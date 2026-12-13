#pragma once

#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::simulation::planet {

struct InitialEnergyWave {
    world::Vector3Double cyclesPerMeter;
    double phaseCycles{};
};

} // namespace derivean::simulation::planet
