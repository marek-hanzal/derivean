#pragma once

#include "terrain-tile-manager/schema/TerrainTileBoundsKey.hpp"
#include "terrain-tile-manager/schema/TerrainTileRepresentationKind.hpp"

#include <compare>
#include <cstddef>
#include <cstdint>

namespace derivean::render::terrainTileManager {

// Atomic tile cache identity strictly decoupled from neighbor coarse-edge flags so neighbor LOD changes never trigger
// cache misses, CPU recompilation, or boundary projection artifacts.
struct TerrainTileKey {
    std::int32_t westMeters = 0;
    std::int32_t northMeters = 0;
    std::int32_t edgeMeters = 0;
    TerrainTileRepresentationKind representationKind = TerrainTileRepresentationKind::SurfaceMeshlet;
    std::uint64_t sourceMatterRevision = 0U;
    std::uint64_t liveOverlayRevision = 0U;

    [[nodiscard]] friend bool operator==(const TerrainTileKey&, const TerrainTileKey&) noexcept = default;
    [[nodiscard]] friend auto operator<=>(const TerrainTileKey&, const TerrainTileKey&) noexcept = default;
};

struct TerrainTileKeyHash {
    [[nodiscard]] std::size_t operator()(const TerrainTileKey& key) const noexcept {
        std::uint64_t hash = 0x9E3779B97F4A7C15ULL;
        const auto mixWord = [&](std::uint64_t value) noexcept {
            hash ^= value + 0x9E3779B97F4A7C15ULL + (hash << 6U) + (hash >> 2U);
        };
        mixWord(static_cast<std::uint64_t>(static_cast<std::uint32_t>(key.westMeters)));
        mixWord(static_cast<std::uint64_t>(static_cast<std::uint32_t>(key.northMeters)));
        mixWord((static_cast<std::uint64_t>(static_cast<std::uint32_t>(key.edgeMeters)) << 8U) |
                static_cast<std::uint64_t>(key.representationKind));
        mixWord(key.sourceMatterRevision);
        mixWord(key.liveOverlayRevision);
        return static_cast<std::size_t>(hash);
    }
};

[[nodiscard]] constexpr TerrainTileBoundsKey makeTerrainTileBoundsKey(const TerrainTileKey& key) noexcept {
    return TerrainTileBoundsKey{
        .westMeters = key.westMeters,
        .northMeters = key.northMeters,
        .edgeMeters = key.edgeMeters,
    };
}

} // namespace derivean::render::terrainTileManager
