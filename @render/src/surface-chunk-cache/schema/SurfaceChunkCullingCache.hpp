#pragma once

#include "surface-chunk-cache/fn/HashSurfaceChunkKeys.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkBoundsKey.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkCacheIdentity.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkCullingBounds.hpp"

#include <cstdint>
#include <unordered_map>

namespace derivean::render::world {

struct SurfaceChunkCullingCache {
    SurfaceChunkCacheIdentity identity{};
    bool hasIdentity = false;
    std::uint64_t frameCounter = 0U;
    std::unordered_map<SurfaceChunkBoundsKey, SurfaceChunkCullingBounds, SurfaceChunkBoundsKeyHash> entries;
};

} // namespace derivean::render::world
