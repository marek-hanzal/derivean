#pragma once

#include <array>

namespace derivean::simulation::parallelBrittleBonds {

struct ParallelBondLoading {
    double driverStiffnessNewtonsPerMeter;
    std::array<double, 2> supportStiffnessNewtonsPerMeter;
    std::array<double, 2> separationWorkJoules;
    // A positive force threshold is applied in addition to the surface work.
    std::array<double, 2> minimumOpeningForceNewtons{};
};

} // namespace derivean::simulation::parallelBrittleBonds
