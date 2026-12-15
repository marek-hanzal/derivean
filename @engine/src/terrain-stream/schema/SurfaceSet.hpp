#pragma once
#include "terrain-stream/schema/SurfacePageUsage.hpp"
#include "terrain-surface/schema/SurfaceTile.hpp"
#include <map>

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
    // Before native overlap removal. The face and atlas upper bounds use the same
    // slot eligibility and row rounding as the eventual renderer.
    std::size_t faceBytes = 0;
    std::size_t atlasBytes = 0;
    // Transient worker index. Immutable publications keep this empty.
    std::map<voxelGrid::VoxelIndex, SurfacePageUsage> pages;
};
} // namespace derivean::engine::terrainStream
