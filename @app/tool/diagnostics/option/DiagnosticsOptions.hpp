#pragma once

#include "AblationExperimentRunner.hpp"

#include <cstdint>
#include <vector>

namespace derivean::application::tool {

struct DiagnosticsOptions {
    std::uint64_t liveStepCount = 120ULL;
    double stepDeltaSeconds = 1.0 / 60.0;
    double jumpDurationDays = 0.0;
    double durationYears = -1.0;
    bool runAblationExperiment = false;
    std::vector<PhysicsToggleOverride> toggleOverrides;
    double targetCellSpacingKilometers = 110.0;
    std::uint32_t lloydRelaxationIterations = 12U;
    std::uint64_t randomSeed = 42ULL;
    double probeLatitudeDegrees = 12.0;
    double probeLongitudeDegrees = 25.0;
    double jumpDurationSeconds = 0.0;
};

} // namespace derivean::application::tool
