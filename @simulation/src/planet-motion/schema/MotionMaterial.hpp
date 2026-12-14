#pragma once
#include "thermodynamics/schema/ThermodynamicState.hpp"
#include <vector>

namespace derivean::simulation::motion {
struct MotionMaterial {
    std::vector<thermodynamics::ThermodynamicState> states;
    std::vector<double> soundSpeedMetersPerSecond;
};
} // namespace derivean::simulation::motion
