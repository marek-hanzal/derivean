#pragma once
#include "terrain-stream/schema/TerrainFrame.hpp"

namespace derivean::engine::test::terrainChecks {
// Return the number of pixel centres at which the additional native tile would win the depth test.
[[nodiscard]] std::size_t checkTileOcclusion(const terrainStream::TerrainFrame& frame,
                                             const terrainDetail::SurfaceTile& candidate);
} // namespace derivean::engine::test::terrainChecks
