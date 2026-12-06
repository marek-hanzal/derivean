#pragma once

#include <cstdint>

namespace derivean::simulation::planet {

struct PlanetStepMetrics {
    std::uint32_t executedSubstepCount = 0;
    double actualSubstepSeconds = 0.0;
    double maximumCourantNumber = 0.0;
};

} // namespace derivean::simulation::planet
