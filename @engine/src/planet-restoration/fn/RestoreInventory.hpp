#pragma once
#include "spatial-index/fn/SpatialIndex.hpp"

namespace derivean::engine::planetRestoration {
[[nodiscard]] std::expected<void, std::string> checkLayerReferences(std::size_t pointCount,
                                                                    std::span<const std::size_t> layers);
// Build the spatial index and check overlaps for validated S01 field columns.
[[nodiscard]] std::expected<world::MatterView, std::string> restoreInventory(const world::MaterialFields& fields);
} // namespace derivean::engine::planetRestoration
