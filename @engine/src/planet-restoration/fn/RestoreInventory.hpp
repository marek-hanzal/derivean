#pragma once
#include "spatial-index/fn/SpatialIndex.hpp"

namespace derivean::engine::planetRestoration {
[[nodiscard]] world::SpatialLayout restoreLayout(std::span<const world::MaterialVolume> extents);

// Build the spatial index and check overlaps for validated S01 field columns.
[[nodiscard]] std::expected<world::MatterView, std::string> restoreInventory(const world::MaterialFields& fields,
                                                                             world::SpatialLayout layout);

[[nodiscard]] inline std::expected<world::MatterView, std::string> restoreInventory(
    const world::MaterialFields& fields) {
    return restoreInventory(fields, restoreLayout(fields.extents));
}
} // namespace derivean::engine::planetRestoration
