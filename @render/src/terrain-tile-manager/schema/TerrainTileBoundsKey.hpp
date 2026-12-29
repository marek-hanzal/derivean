#pragma once

#include <compare>
#include <cstddef>
#include <cstdint>

namespace derivean::render::terrainTileManager {

// Integer chart-space footprint identity of one quadtree leaf tile.
struct TerrainTileBoundsKey {
    std::int32_t westMeters = 0;
    std::int32_t northMeters = 0;
    std::int32_t edgeMeters = 0;

    [[nodiscard]] friend bool operator==(const TerrainTileBoundsKey&, const TerrainTileBoundsKey&) noexcept = default;
    [[nodiscard]] friend auto operator<=>(const TerrainTileBoundsKey&, const TerrainTileBoundsKey&) noexcept = default;
};

struct TerrainTileBoundsKeyHash {
    [[nodiscard]] std::size_t operator()(const TerrainTileBoundsKey& key) const noexcept {
        std::uint64_t hash = 0x9E3779B97F4A7C15ULL;
        const auto mixWord = [&](std::uint64_t value) noexcept {
            hash ^= value + 0x9E3779B97F4A7C15ULL + (hash << 6U) + (hash >> 2U);
        };
        mixWord(static_cast<std::uint64_t>(static_cast<std::uint32_t>(key.westMeters)));
        mixWord(static_cast<std::uint64_t>(static_cast<std::uint32_t>(key.northMeters)));
        mixWord(static_cast<std::uint64_t>(static_cast<std::uint32_t>(key.edgeMeters)));
        return static_cast<std::size_t>(hash);
    }
};

} // namespace derivean::render::terrainTileManager
