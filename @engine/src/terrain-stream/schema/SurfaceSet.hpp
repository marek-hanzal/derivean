#pragma once
#include "terrain-surface/schema/SurfaceTile.hpp"

namespace derivean::engine::terrainStream {
struct SurfaceSet {
    using Tile = std::shared_ptr<const terrainDetail::SurfaceTile>;
    // Published sets are ordered by lower corner, independent of flight direction and worker completion order.
    std::vector<Tile> tiles;
    std::size_t requestedCount = 0;
    std::size_t reusedCount = 0;
    std::size_t storageBytes = 0;
    std::size_t faceCount = 0;
    bool budgetExceeded = false;
};
} // namespace derivean::engine::terrainStream
