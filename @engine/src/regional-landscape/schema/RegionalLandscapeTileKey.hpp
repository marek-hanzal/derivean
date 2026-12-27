#pragma once

#include <cstddef>
#include <cstdint>

namespace derivean::engine::regionalLandscape {

// Canonical cubed-sphere regional landscape tile key (Putman & Lin 2007 face ordering 0:+X..5:-Z).
struct RegionalLandscapeTileKey {
    std::uint32_t cubeFaceIndex = 0U;
    std::uint32_t tileColumn = 0U;
    std::uint32_t tileRow = 0U;

    [[nodiscard]] friend bool operator==(const RegionalLandscapeTileKey& first,
                                         const RegionalLandscapeTileKey& second) noexcept = default;
};

struct RegionalLandscapeTileKeyHash {
    [[nodiscard]] std::size_t operator()(const RegionalLandscapeTileKey& key) const noexcept {
        std::uint64_t packed = (static_cast<std::uint64_t>(key.cubeFaceIndex) << 40U) |
                               (static_cast<std::uint64_t>(key.tileColumn) << 20U) |
                               static_cast<std::uint64_t>(key.tileRow);
        packed = (packed ^ (packed >> 30U)) * 0xBF58476D1CE4E5B9ULL;
        packed = (packed ^ (packed >> 27U)) * 0x94D049BB133111EBULL;
        packed ^= packed >> 31U;
        return static_cast<std::size_t>(packed);
    }
};

} // namespace derivean::engine::regionalLandscape
