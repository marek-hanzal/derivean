#pragma once

#include "stratified-continuum/schema/StratifiedMatterVolumeTileKey.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::engine::stratifiedDaytimeCoupling {

// Composite key uniquely identifying one live physical hazard event applied to one StratifiedMatterVolumeTile
// so committed impactor excavations and coseismic impulses execute deterministically once per (event, tile).
struct StratifiedEventTileApplicationKey {
    std::uint64_t eventIdentifier = 0U;
    stratifiedContinuum::StratifiedMatterVolumeTileKey tileKey{};

    [[nodiscard]] friend bool operator==(const StratifiedEventTileApplicationKey&,
                                         const StratifiedEventTileApplicationKey&) noexcept = default;
};

struct StratifiedEventTileApplicationKeyHash {
    [[nodiscard]] std::size_t operator()(const StratifiedEventTileApplicationKey& key) const noexcept {
        const std::size_t tileHash = stratifiedContinuum::StratifiedMatterVolumeTileKeyHash{}(key.tileKey);
        const std::uint64_t mixed = key.eventIdentifier * 0x9E37'79B9'7F4A'7C15ULL ^
                                    (static_cast<std::uint64_t>(tileHash) + 0x9E37'79B9ULL +
                                     (key.eventIdentifier << 6U) + (key.eventIdentifier >> 2U));
        return static_cast<std::size_t>(mixed);
    }
};

} // namespace derivean::engine::stratifiedDaytimeCoupling
