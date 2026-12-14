#pragma once
#include "voxel-render/schema/FlightTerrain.hpp"
#include <expected>
#include <span>
#include <string>

namespace derivean::engine::terrainDetail {
struct Coverage;
}

namespace derivean::engine::voxelStream {
struct Frame;
}

namespace derivean::render {
using FlightTile = std::shared_ptr<const engine::terrainDetail::SurfaceTile>;

// Visible indices belong to this coverage. Omit a pending native frame, never the underlying exterior.
// The previous frame serves only to recover unchanged, immutable products.
[[nodiscard]] std::expected<std::shared_ptr<const FlightTerrain>, std::string> prepareFlightTerrain(
    const engine::terrainDetail::Coverage& coverage, std::span<const std::size_t> visibleRegions,
    const engine::voxelStream::Frame* nativeFrame = nullptr, const FlightTerrain* previous = nullptr,
    std::span<const FlightTile> surfaceTiles = {});
} // namespace derivean::render
