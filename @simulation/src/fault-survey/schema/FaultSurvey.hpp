#pragma once

#include "fault-survey/schema/FaultTrace.hpp"

#include <vector>

namespace derivean::simulation::planet {

// Display and spatial indices of a single committed state. Each intersected
// cell references the same trace, including across panel boundaries.
struct FaultSurvey {
    std::vector<FaultTrace> traces;
    std::vector<std::vector<std::uint32_t>> tracesByCell;
};

} // namespace derivean::simulation::planet
