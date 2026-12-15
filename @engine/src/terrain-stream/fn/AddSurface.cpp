#include "terrain-stream/constant/SurfaceBudget.hpp"
#include "terrain-stream/fn/SurfaceReuse.hpp"
#include "terrain-surface/fn/SurfacePage.hpp"
#include <algorithm>

namespace derivean::engine::terrainStream {
bool addSurface(SurfaceSet& set, SurfaceSet::Tile tile) {
    if (!tile || !tile->geometry || set.tiles.size() >= maximumSurfaceTiles ||
        tile->storageBytes > maximumSurfaceBytes - set.storageBytes ||
        tile->faceCount > maximumSurfaceFaces - set.faceCount) {
        set.budgetExceeded = true;
        return false;
    }

    // Selection supplies distinct tiles in priority order. A neighbour can widen
    // the entire page, including earlier faces. Commit only after repricing it.
    const auto origin = terrainDetail::surfacePageOrigin(tile->box.lower);
    const auto found = set.pages.find(origin);
    const auto prior = found == set.pages.end() ? SurfacePageUsage{} : found->second;
    const SurfacePageUsage next{prior.faces + tile->faceCount,
                                prior.textureBound + terrainDetail::surfaceTextureBound(*tile->geometry),
                                prior.extraChannels + terrainDetail::surfaceExtraChannels(*tile->geometry)};
    const auto faceBytes = set.faceBytes - prior.faces * terrainDetail::surfaceFaceStrideBytes(prior.textureBound) +
                           next.faces * terrainDetail::surfaceFaceStrideBytes(next.textureBound);
    const auto atlasBytes = set.atlasBytes - terrainDetail::surfaceAtlasBytes(prior.textureBound, prior.extraChannels) +
                            terrainDetail::surfaceAtlasBytes(next.textureBound, next.extraChannels);
    if (terrainDetail::surfaceAtlasHeight(next.textureBound, next.extraChannels) >
            terrainDetail::maximumSurfaceAtlasHeight ||
        faceBytes > maximumSurfaceFaceBytes || atlasBytes > maximumSurfacePageBytes - faceBytes) {
        set.budgetExceeded = true;
        return false;
    }

    if (set.tiles.size() == set.tiles.capacity()) {
        set.tiles.reserve(std::min(maximumSurfaceTiles, 2 * set.tiles.size() + 1));
    }
    set.pages.insert_or_assign(origin, next);
    set.storageBytes += tile->storageBytes;
    set.faceCount += tile->faceCount;
    set.faceBytes = faceBytes;
    set.atlasBytes = atlasBytes;
    set.tiles.push_back(std::move(tile));
    return true;
}
} // namespace derivean::engine::terrainStream
