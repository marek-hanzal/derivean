#pragma once
#include "spatial-index/fn/SpatialIndex.hpp"

namespace derivean::engine::planetRestoration {
// Build the spatial index and check overlaps for validated S01 field columns.
[[nodiscard]] std::expected<world::MatterView, std::string> restoreInventory(const world::MaterialFields& fields,
                                                                             world::SpatialLayout layout);

} // namespace derivean::engine::planetRestoration
