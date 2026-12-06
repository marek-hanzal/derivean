#pragma once

#include <cstdint>

namespace derivean::simulation::planet {

struct PlanetStepMetrics {
    std::uint32_t executedSubstepCount = 0U;
    double actualSubstepSeconds = 0.0;
    double executedDeltaSeconds = 0.0;
    double remainingDeltaSeconds = 0.0;
    double maximumCourantNumber = 0.0;
    bool substepBudgetExhausted = false;
};

} // namespace derivean::simulation::planet
