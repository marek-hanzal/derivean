#pragma once

#include "mantle-transport/schema/MantleNetwork.hpp"
#include "mantle-transport/schema/MantleWorkspace.hpp"
#include "thermal-evolution/schema/SilicateColumnState.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <span>

namespace derivean::simulation::planet {

// Return the paired loop rates and free-surface requests for a single
// settlement. The uncoupled opening rates survive for partial replay.
[[nodiscard]] bool couplePlateTransport(const world::WorldGrid& grid, const MantleNetwork& network,
                                        const SilicateColumnState& columns, std::span<const MantleResponse> responses,
                                        std::span<const double> rates, std::span<const double> upperResistance,
                                        double seconds, MantleWorkspace& workspace);

} // namespace derivean::simulation::planet
