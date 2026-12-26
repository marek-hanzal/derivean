#pragma once

#include <cstddef>
#include <cstdint>

namespace derivean::engine::surfaceClutter {

struct SurfaceClutterTileKey {
    std::int64_t tileIndexX = 0;
    std::int64_t tileIndexZ = 0;
    std::uint8_t tier = 0U;

    [[nodiscard]] friend bool operator==(const SurfaceClutterTileKey&, const SurfaceClutterTileKey&) noexcept = default;
};

struct SurfaceClutterTileKeyHash {
    [[nodiscard]] std::size_t operator()(const SurfaceClutterTileKey& key) const noexcept {
        std::uint64_t hash = static_cast<std::uint64_t>(key.tileIndexX) * 0x9E3779B97F4A7C15ULL ^
                             static_cast<std::uint64_t>(key.tileIndexZ) * 0xBF58476D1CE4E5B9ULL ^
                             static_cast<std::uint64_t>(key.tier) * 0x94D049BB133111EBULL;
        hash = (hash ^ (hash >> 30U)) * 0xBF58476D1CE4E5B9ULL;
        hash = (hash ^ (hash >> 27U)) * 0x94D049BB133111EBULL;
        return static_cast<std::size_t>(hash ^ (hash >> 31U));
    }
};

} // namespace derivean::engine::surfaceClutter
