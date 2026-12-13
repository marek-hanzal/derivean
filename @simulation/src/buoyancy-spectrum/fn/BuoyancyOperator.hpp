#pragma once

#include "buoyancy-spectrum/schema/BuoyancyOperator.hpp"
#include "mantle-flow/schema/MantleEdge.hpp"
#include "world-grid/schema/WorldGrid.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::planet {

// Use all undirected faces in the same canonical order as the mantle network.
[[nodiscard]] std::optional<BuoyancyOperator> buildBuoyancyOperator(const world::WorldGrid& grid,
                                                                    std::span<const MantleEdge> edges);

} // namespace derivean::simulation::planet
