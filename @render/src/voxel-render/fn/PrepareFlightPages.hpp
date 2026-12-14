#pragma once
#include "voxel-render/fn/PrepareFlightTerrain.hpp"

namespace derivean::render {
[[nodiscard]] std::expected<void, std::string> prepareFlightPages(FlightTerrain& terrain,
                                                                  const engine::terrainDetail::Coverage& coverage,
                                                                  std::span<const FlightTile> tiles,
                                                                  const engine::voxelStream::Frame* nativeFrame,
                                                                  const FlightTerrain* previous);
} // namespace derivean::render
