#pragma once
#include "terrain-stream/service/TerrainStream.hpp"

namespace derivean::engine::test::terrainChecks {
void checkInclinedLimit();
void checkSurfaceAdmission(const terrainStream::TerrainStream::Snapshot& snapshot, const camera::FlightView& view,
                           std::optional<voxelGrid::VoxelIndex> target = std::nullopt);
} // namespace derivean::engine::test::terrainChecks
