#pragma once

#include "terrain-tile-manager/schema/CompiledTerrainTile.hpp"
#include "terrain-tile-manager/schema/TerrainTileKey.hpp"

#include <cstdint>
#include <memory>
#include <unordered_map>
#include <unordered_set>

namespace derivean::render::terrainTileManager {

// Resident CPU tile cache entry carrying its compiled atomic solid + fluid payload and last-used frame stamp.
struct CachedTerrainTileEntry {
    std::shared_ptr<const CompiledTerrainTile> tile;
    std::uint64_t lastUsedFrame = 0U;
};

using TerrainTileCpuCacheMap = std::unordered_map<TerrainTileKey, CachedTerrainTileEntry, TerrainTileKeyHash>;
using TerrainTileKeySet = std::unordered_set<TerrainTileKey, TerrainTileKeyHash>;
using TerrainTileBoundsSet = std::unordered_set<TerrainTileBoundsKey, TerrainTileBoundsKeyHash>;
using TerrainTileRepresentationHistoryMap =
    std::unordered_map<TerrainTileBoundsKey, TerrainTileRepresentationKind, TerrainTileBoundsKeyHash>;

} // namespace derivean::render::terrainTileManager
