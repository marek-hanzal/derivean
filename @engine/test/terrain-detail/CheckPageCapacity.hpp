#pragma once
#include "terrain-detail/schema/Selection.hpp"
#include "terrain-stream/schema/TerrainFrame.hpp"

namespace derivean::engine::test::terrainChecks {
void checkPageCapacity(const terrainStream::TerrainFrame& frame, const terrainDetail::Selection& selection);
} // namespace derivean::engine::test::terrainChecks
