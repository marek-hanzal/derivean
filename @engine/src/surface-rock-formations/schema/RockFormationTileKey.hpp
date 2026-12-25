#pragma once

#include <cstddef>
#include <cstdint>

namespace derivean::engine::surfaceRockFormations {

// Identifies a chart-aligned 16 m x 16 m rock-formation tile at a discrete level of detail and planet revision.
struct RockFormationTileKey {
    std::int32_t tileIndexX = 0;
    std::int32_t tileIndexZ = 0;
    std::uint32_t levelOfDetail = 0U;
    std::uint64_t planetRevision = 0U;

    [[nodiscard]] friend bool operator==(const RockFormationTileKey&, const RockFormationTileKey&) noexcept = default;
};

struct RockFormationTileKeyHash {
    [[nodiscard]] std::size_t operator()(const RockFormationTileKey& key) const noexcept {
        std::uint64_t hash = static_cast<std::uint64_t>(static_cast<std::uint32_t>(key.tileIndexX));
        hash ^= static_cast<std::uint64_t>(static_cast<std::uint32_t>(key.tileIndexZ)) << 32U;
        hash ^= (static_cast<std::uint64_t>(key.levelOfDetail) * 0x9E3779B97F4A7C15ULL);
        hash ^= key.planetRevision * 0xBF58476D1CE4E5B9ULL;
        hash ^= hash >> 30U;
        hash *= 0xBF58476D1CE4E5B9ULL;
        hash ^= hash >> 27U;
        hash *= 0x94D049BB133111EBULL;
        hash ^= hash >> 31U;
        return static_cast<std::size_t>(hash);
    }
};

} // namespace derivean::engine::surfaceRockFormations
