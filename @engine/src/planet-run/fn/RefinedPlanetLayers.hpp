#pragma once
#include "planet-run/schema/Snapshot.hpp"
#include <expected>
#include <string>
#include <vector>

namespace derivean::engine::planetRun {
[[nodiscard]] std::expected<std::vector<std::size_t>, std::string> refinedPlanetLayers(
    const Snapshot& base, const world::MatterView& candidate);
} // namespace derivean::engine::planetRun
