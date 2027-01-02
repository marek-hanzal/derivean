#pragma once

#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/schema/ColumnContextSpatialEnvelopeTile.hpp"
#include "spatial-layout/fn/TiledLayout2D.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <limits>
#include <span>

namespace derivean::terrain::sparseSdf {

[[nodiscard]] inline ColumnContextSpatialEnvelopeTile makeDefaultColumnContextSpatialEnvelopeTile() noexcept {
    ColumnContextSpatialEnvelopeTile tile{};
    tile.surfaceElevationsMeters.fill(0.0f);
    tile.upwardMarginsMeters.fill(2.0f);
    tile.downwardMarginsMeters.fill(2.0f);
    tile.tileMinimumElevationMeters = 0.0f;
    tile.tileMaximumElevationMeters = 0.0f;
    tile.tileMaximumUpwardMarginMeters = 2.0f;
    tile.tileMaximumDownwardMarginMeters = 2.0f;
    return tile;
}

inline void refreshColumnContextSpatialEnvelopeTileSummary(ColumnContextSpatialEnvelopeTile& tile) noexcept {
    float minimumElevation = std::numeric_limits<float>::infinity();
    float maximumElevation = -std::numeric_limits<float>::infinity();
    float maximumUpward = -std::numeric_limits<float>::infinity();
    float maximumDownward = -std::numeric_limits<float>::infinity();
    for (std::uint32_t cellIndex = 0U; cellIndex < spatialLayout::tiledGrid2DCellsPerTile; ++cellIndex) {
        const float elevation = tile.surfaceElevationsMeters[cellIndex];
        minimumElevation = std::min(minimumElevation, elevation);
        maximumElevation = std::max(maximumElevation, elevation);
        maximumUpward = std::max(maximumUpward, tile.upwardMarginsMeters[cellIndex]);
        maximumDownward = std::max(maximumDownward, tile.downwardMarginsMeters[cellIndex]);
    }
    tile.tileMinimumElevationMeters = minimumElevation;
    tile.tileMaximumElevationMeters = maximumElevation;
    tile.tileMaximumUpwardMarginMeters = maximumUpward;
    tile.tileMaximumDownwardMarginMeters = maximumDownward;
}

inline void markColumnContextEnvelopeTileDirty(std::array<std::uint64_t, 4U>& dirtyTileMasks,
                                               std::uint32_t mortonTileIndex) noexcept {
    dirtyTileMasks[mortonTileIndex >> 6U] |= (1ULL << (mortonTileIndex & 63U));
}

inline void refreshDirtyColumnContextEnvelopeTileSummaries(
    std::span<ColumnContextSpatialEnvelopeTile> ringTiles,
    const std::array<std::uint64_t, 4U>& dirtyTileMasks) noexcept {
    for (std::uint32_t wordIndex = 0U; wordIndex < 4U; ++wordIndex) {
        std::uint64_t activeBits = dirtyTileMasks[wordIndex];
        while (activeBits != 0ULL) {
            const auto bitIndex = static_cast<std::uint32_t>(std::countr_zero(activeBits));
            refreshColumnContextSpatialEnvelopeTileSummary(ringTiles[(wordIndex << 6U) | bitIndex]);
            activeBits &= (activeBits - 1ULL);
        }
    }
}

[[nodiscard]] constexpr std::uint32_t computeColumnContextEnvelopeRingTileOffset(std::uint32_t ringIndex) noexcept {
    return ringIndex * sparseSdfClipmapEnvelopeTilesPerRing;
}

} // namespace derivean::terrain::sparseSdf
