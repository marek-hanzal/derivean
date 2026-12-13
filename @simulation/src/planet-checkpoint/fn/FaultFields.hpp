#pragma once

#include "fault-history/schema/FaultState.hpp"
#include "world-archive/fn/Encoding.hpp"

namespace derivean::simulation::planet {

// Fixed cardinality from the validated reference grid. No shape, spatial
// lookup or right endpoint is taken from the archive.
inline void faultFields(auto& stream, auto& state) {
    for (auto& marker : state.markers) {
        auto& response = marker.response;
        stream(marker.direction, marker.normal, response.elasticNormalStrain, response.elasticStrikeStrain,
               response.elasticVerticalStrain, response.openingMeters, response.strikeSlipMeters,
               response.verticalSlipMeters, response.fractured, marker.firstFailure.epochSeconds,
               marker.firstFailure.localSeconds, marker.lengthMeters, marker.depthMeters, marker.accumulatedSlipMeters,
               marker.tensileFailure, marker.shearFailure);
    }
}

} // namespace derivean::simulation::planet
