#pragma once

#include "mantle-flow/schema/MantleMotion.hpp"
#include "mantle-flow/schema/MantleResponse.hpp"
#include "world-grid/schema/WorldGrid.hpp"

#include <optional>
#include <span>
#include <vector>

namespace derivean::simulation::planet {

// Unrefined silicate layers from the core outwards, indexed by layer * totalCellCount + surface cell.
[[nodiscard]] std::optional<std::vector<MantleMotion>> mantleCirculation(const world::WorldGrid& grid,
                                                                         std::span<const MantleResponse> responses);

} // namespace derivean::simulation::planet
