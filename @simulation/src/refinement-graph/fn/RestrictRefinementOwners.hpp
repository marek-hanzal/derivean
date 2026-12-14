#pragma once
#include "material-geometry/schema/SpaceBox.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <cstdint>
#include <expected>
#include <string>
#include <vector>

namespace derivean::simulation::refinement {
[[nodiscard]] std::expected<void, std::string> restrictRefinementOwners(const world::MatterView& matter,
                                                                        world::SpaceBox region,
                                                                        std::vector<std::uint32_t>& owners);
} // namespace derivean::simulation::refinement
