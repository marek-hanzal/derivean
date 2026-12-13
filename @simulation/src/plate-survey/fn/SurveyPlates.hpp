#pragma once

#include "mantle-flow/schema/MantleFlow.hpp"
#include "mantle-transport/schema/MantleNetwork.hpp"
#include "plate-transport/schema/PlateWorkspace.hpp"
#include "world-grid/schema/WorldGrid.hpp"

#include <span>

namespace derivean::simulation::planet {

// Publish only when the interval has passed the common mass and heat settlement.
[[nodiscard]] bool surveyPlates(const world::WorldGrid& grid, const MantleNetwork& network,
                                std::span<const double> closingHeightsMeters, PlateWorkspace& workspace,
                                MantleFlow& flow);

} // namespace derivean::simulation::planet
