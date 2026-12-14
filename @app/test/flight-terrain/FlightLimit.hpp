#pragma once
#include "flight-terrain/FlightControls.hpp"
#include "terrain-stream/service/TerrainStream.hpp"

namespace derivean::application::test::flightTerrain {
void compareSurfaceLimit(GraphicsDevice& graphics, const engine::terrainStream::TerrainStream::Snapshot& snapshot,
                         const FlightView& view, std::optional<engine::voxelGrid::VoxelIndex> target = std::nullopt);
void compareInclinedLimit(GraphicsDevice& graphics);
} // namespace derivean::application::test::flightTerrain
