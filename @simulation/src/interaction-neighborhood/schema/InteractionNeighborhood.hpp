#pragma once
#include "interaction-neighborhood/schema/InteractionCandidate.hpp"
#include "matter-contact/schema/MatterContactReading.hpp"
#include <vector>

namespace derivean::simulation {
struct InteractionNeighborhood {
    std::vector<InteractionCandidate> candidates;
    // Occupied pairs and exposed patches, including exact centroids and one trace per side.
    world::MatterContactReading contacts;
};
} // namespace derivean::simulation
