#pragma once
#include "terrain-stream/service/TerrainStream.hpp"

namespace derivean::engine::test::terrainChecks {
void checkSurfaceAdmission(const terrainStream::TerrainStream::Snapshot& snapshot, const camera::FlightView& view);
} // namespace derivean::engine::test::terrainChecks
