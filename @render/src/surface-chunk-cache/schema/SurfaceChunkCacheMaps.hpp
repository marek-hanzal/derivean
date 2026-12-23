#pragma once

#include "surface-chunk-cache/fn/HashSurfaceChunkKeys.hpp"
#include "surface-chunk-cache/schema/CachedDynamicChunkBase.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkCacheKey.hpp"

#include <unordered_map>
#include <unordered_set>

namespace derivean::render::world {

using SurfaceChunkGeometryMap =
    std::unordered_map<SurfaceChunkCacheKey, CachedSurfaceChunkGeometry, SurfaceChunkCacheKeyHash>;
using SurfaceChunkKeySet = std::unordered_set<SurfaceChunkCacheKey, SurfaceChunkCacheKeyHash>;
using DynamicChunkBaseMap = std::unordered_map<SurfaceChunkCacheKey, CachedDynamicChunkBase, SurfaceChunkCacheKeyHash>;

} // namespace derivean::render::world
