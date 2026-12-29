#pragma once

#include "terrain-tile-manager/schema/CompiledTerrainTile.hpp"
#include "terrain-tile-manager/schema/TerrainTileBoundsKey.hpp"

#include <cstdint>
#include <memory>
#include <unordered_map>
#include <unordered_set>

namespace derivean::render::terrainTileManager {

struct CachedTerrainTileEntry {
    std::shared_ptr<const CompiledTerrainTile> tile;
    std::uint64_t lastUsedFrame = 0U;
};

using TerrainTileCpuCacheMap =
    std::unordered_map<TerrainTileBoundsKey, CachedTerrainTileEntry, TerrainTileBoundsKeyHash>;
using TerrainTileBoundsSet = std::unordered_set<TerrainTileBoundsKey, TerrainTileBoundsKeyHash>;

} // namespace derivean::render::terrainTileManager
