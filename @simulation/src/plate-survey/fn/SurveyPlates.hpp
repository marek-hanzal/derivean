#pragma once

#include "mantle-flow/schema/MantleFlow.hpp"
#include "mantle-transport/schema/MantleNetwork.hpp"
#include "plate-transport/schema/PlateWorkspace.hpp"
#include "world-grid/schema/WorldGrid.hpp"

#include <span>

namespace derivean::simulation::planet {

// Publish only after common settlement. Reuse requires the exact upper rates
// reconstructed from this interval’s signed transfers for the same duration.
[[nodiscard]] bool surveyPlates(const world::WorldGrid& grid, const MantleNetwork& network,
                                std::span<const double> closingHeightsMeters, PlateWorkspace& workspace,
                                MantleFlow& flow, bool reuseSurfaceMotion = false);

} // namespace derivean::simulation::planet
