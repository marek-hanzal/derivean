#pragma once

#include <cstdint>

namespace derivean::render::terrainTileManager {

// Authoritative content revision stamped inside compiled tiles and GPU slots (NEVER part of the spatial slot key!) so
// stale rev N GPU slots remain visible while rev N+1 bakes asynchronously and swaps atomically per tile.
struct TerrainTileContentRevision {
    std::uint64_t sourceMatterRevision = 0U;
    std::uint64_t liveOverlayRevision = 0U;

    [[nodiscard]] friend bool operator==(const TerrainTileContentRevision&,
                                         const TerrainTileContentRevision&) noexcept = default;
};

} // namespace derivean::render::terrainTileManager
