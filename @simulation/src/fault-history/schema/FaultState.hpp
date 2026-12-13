#pragma once

#include "fault-history/schema/FaultMarker.hpp"

#include <vector>

namespace derivean::simulation::planet {

struct FaultState {
    // Initial sampling order is stable, current cell ownership is spatial.
    std::vector<FaultMarker> markers;
};

} // namespace derivean::simulation::planet
