#include "voxel/type/Cover.hpp"

namespace derivean {

SurfaceCover coverAt(const TerrainCover& cover, Cell surface) {
    const Cell key = chunkOf(surface);
    const auto chunk = cover.find(key);
    return chunk == cover.end() ? SurfaceCover{} : coverAt(chunk->second, surface - key * ChunkSide);
}

void setCover(TerrainCover& cover, Cell surface, SurfaceCover deposit) {
    const Cell key = chunkOf(surface);
    const uint16_t index = coverIndex(surface - key * ChunkSide);
    if (deposit.steps) {
        cover[key].insert_or_assign(index, deposit);
    } else if (const auto chunk = cover.find(key); chunk != cover.end()) {
        chunk->second.erase(index);
        if (chunk->second.empty()) cover.erase(chunk);
    }
}

} // namespace derivean
