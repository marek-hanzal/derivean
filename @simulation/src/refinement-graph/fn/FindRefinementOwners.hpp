#pragma once
#include "material-geometry/schema/SpaceBox.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <cstdint>
#include <expected>
#include <string>
#include <vector>

namespace derivean::simulation::refinement {
[[nodiscard]] std::expected<std::vector<std::uint32_t>, std::string> findRefinementOwners(
    const world::MatterView& matter, world::SpaceBox region, std::uint64_t& remainingTests);
} // namespace derivean::simulation::refinement
