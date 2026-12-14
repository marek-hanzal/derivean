#pragma once
#include "interaction-neighborhood/schema/InteractionCandidate.hpp"
#include "interaction-neighborhood/schema/InteractionNeighborhoodQuery.hpp"
#include "matter-contact/schema/MatterContactReading.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <vector>

namespace derivean::simulation {
struct InteractionNeighborhood {
    world::MatterView matter;
    InteractionNeighborhoodQuery query;
    std::vector<InteractionCandidate> candidates;
    // Occupied pairs and exposed patches, including exact centroids and one trace per side.
    world::MatterContactReading contacts;
};
} // namespace derivean::simulation
