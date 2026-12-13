#pragma once

#include "fault-survey/schema/FaultTrace.hpp"

namespace derivean::simulation::planet {

// The inspector selects the top and base in reference coordinates.
// Adding height back can round the selected base outside the section.
inline bool intersectsFaultDepth(const FaultTrace& trace, double depthMeters, double surfaceHeightMeters) {
    return depthMeters >= -surfaceHeightMeters && depthMeters <= trace.depthMeters - surfaceHeightMeters;
}

} // namespace derivean::simulation::planet
