#pragma once
#include "spatial-index/fn/SpatialIndex.hpp"

namespace derivean::engine::planetRestoration {
[[nodiscard]] std::expected<void, std::string> checkShellMapping(std::span<const world::MaterialVolume> extents,
                                                                 std::span<const std::size_t> layers,
                                                                 unsigned surfaceRefinements);
[[nodiscard]] std::expected<world::MatterView, std::string> restoreInventory(const world::MaterialFields& fields);
} // namespace derivean::engine::planetRestoration
