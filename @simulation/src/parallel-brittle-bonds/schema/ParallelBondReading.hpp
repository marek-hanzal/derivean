#pragma once

#include <array>
#include <optional>

namespace derivean::simulation::parallelBrittleBonds {

struct ParallelBondReading {
    double ageSeconds = 0.0;
    double imposedDisplacementMeters = 0.0;
    std::array<std::optional<double>, 2> failureAgeSeconds{};
    std::array<double, 2> supportForceNewtons{};
    double elasticEnergyJoules = 0.0;
    double fractureWorkJoules = 0.0;
    double releasedMechanicalEnergyJoules = 0.0;
};

} // namespace derivean::simulation::parallelBrittleBonds
