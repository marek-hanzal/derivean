#pragma once

#include "stratified-continuum/schema/StratifiedMatterVolumeTile.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>

namespace derivean::engine::stratifiedContinuum {

inline constexpr std::size_t maximumOverlappingStratifiedTiles = 4U;

// Fixed-capacity stack collection of active planet-anchored tiles covering a query direction, supporting
// allocation-free partition-of-unity blending across overlapping tile aprons and four-tile cube corners.
struct StratifiedTileOverlapSet {
    std::array<std::shared_ptr<const StratifiedMatterVolumeTile>, maximumOverlappingStratifiedTiles> tiles{};
    std::uint8_t tileCount = 0U;
};

} // namespace derivean::engine::stratifiedContinuum
