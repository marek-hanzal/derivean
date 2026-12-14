#pragma once
#include "spatial-index/fn/SpatialIndex.hpp"
#include <cstddef>
#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::engine::planetRun {
[[nodiscard]] std::expected<std::vector<std::size_t>, std::string> refinedPlanetLayers(
    const world::MatterView& source, std::span<const std::size_t> sourceLayers, const world::MatterView& candidate);
} // namespace derivean::engine::planetRun
