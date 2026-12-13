#pragma once
#include "EventBoundary.hpp"
#include "interval/schema/LocalCoordinate.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"

namespace derivean::engine::test {
struct ShortEventEvidence {
    world::MatterView before;
    world::MatterView after;
    std::vector<EventBoundary> boundaries;
    std::vector<simulation::interval::LocalCoordinate> wakePositions;
    std::uint64_t acceptedIntervals = 0;
    std::uint64_t repetitions = 0;
};
} // namespace derivean::engine::test
