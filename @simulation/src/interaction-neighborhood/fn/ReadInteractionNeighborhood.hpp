#pragma once
#include "interaction-neighborhood/schema/InteractionNeighborhood.hpp"
#include "interaction-neighborhood/schema/InteractionNeighborhoodQuery.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <expected>
#include <string>

namespace derivean::simulation {
// Read the same contact support as world::readMatterContactsWithExactCentroids.
// The search sphere adds diagnostics. It never gives a contact or supplies a weight.
[[nodiscard]] std::expected<InteractionNeighborhood, std::string> readInteractionNeighborhood(
    const world::MatterView& view, const InteractionNeighborhoodQuery& query);
} // namespace derivean::simulation
