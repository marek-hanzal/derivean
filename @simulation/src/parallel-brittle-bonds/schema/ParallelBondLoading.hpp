#pragma once

#include <array>

namespace derivean::simulation::parallelBrittleBonds {

struct ParallelBondLoading {
    double driverStiffnessNewtonsPerMeter;
    std::array<double, 2> supportStiffnessNewtonsPerMeter;
    std::array<double, 2> separationWorkJoules;
};

} // namespace derivean::simulation::parallelBrittleBonds
