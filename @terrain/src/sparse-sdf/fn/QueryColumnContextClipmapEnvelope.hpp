#pragma once

#include "sparse-sdf/schema/ColumnContextClipmapState.hpp"
#include "spatial-layout/fn/MortonCode2D.hpp"
#include "spatial-layout/fn/TiledLayout2D.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>

namespace derivean::terrain::sparseSdf {

// Coarse pre-pass surface height & upward/downward overhang margin envelope query over a brick footprint
// [minimumEastMeters..maximumEastMeters] x [minimumSouthMeters..maximumSouthMeters] used BEFORE allocating brick pool
// slots (zero VRAM wasted on air or deep bedrock). Queries planar 8x8 Morton-ordered envelope tiles (O(1) summary read
// for covered interior tiles, stride-1 SIMD planar scan for boundary tiles, 1.83 MiB total vs 28.31 MiB cpuCells).
inline void queryColumnContextElevationEnvelopeMeters(const ColumnContextClipmapState& clipmapState,
                                                      float minimumEastMeters, float maximumEastMeters,
                                                      float minimumSouthMeters, float maximumSouthMeters,
                                                      float& minimumElevationMetersOut,
                                                      float& maximumElevationMetersOut, float& upwardMarginMetersOut,
                                                      float& downwardMarginMetersOut) noexcept {
    const auto queryRing = [&](const ToroidalClipmapRingState& ring, bool allowBoundaryClamp) noexcept -> bool {
        const std::uint32_t ringTileOffset = ring.bufferBaseCellOffset >> spatialLayout::tiledGrid2DCellsPerTileShift;
        if (!ring.initialized ||
            clipmapState.mortonEnvelopeTiles.size() < ringTileOffset + sparseSdfClipmapEnvelopeTilesPerRing) {
            return false;
        }
        const float originEastMeters = ring.hasPreservedOriginChartMeters
                                           ? ring.preservedOriginEastMeters
                                           : (static_cast<float>(ring.originCellX) * ring.cellSpacingMeters);
        const float originSouthMeters = ring.hasPreservedOriginChartMeters
                                            ? ring.preservedOriginSouthMeters
                                            : (static_cast<float>(ring.originCellZ) * ring.cellSpacingMeters);
        const float minimumCellX = (minimumEastMeters - originEastMeters) / ring.cellSpacingMeters;
        const float maximumCellX = (maximumEastMeters - originEastMeters) / ring.cellSpacingMeters;
        const float minimumCellZ = (minimumSouthMeters - originSouthMeters) / ring.cellSpacingMeters;
        const float maximumCellZ = (maximumSouthMeters - originSouthMeters) / ring.cellSpacingMeters;
        const float maximumValidIndex = static_cast<float>(ring.gridSide - 1U);
        if (!allowBoundaryClamp && (minimumCellX < 0.0f || minimumCellZ < 0.0f || maximumCellX >= maximumValidIndex ||
                                    maximumCellZ >= maximumValidIndex)) {
            return false;
        }
        const auto maximumGridIndex = static_cast<std::int32_t>(ring.gridSide - 1U);
        const std::int32_t minimumGridX =
            std::clamp<std::int32_t>(static_cast<std::int32_t>(std::floor(minimumCellX)) - 1, 0, maximumGridIndex);
        const std::int32_t maximumGridX =
            std::clamp<std::int32_t>(static_cast<std::int32_t>(std::ceil(maximumCellX)) + 1, 0, maximumGridIndex);
        const std::int32_t minimumGridZ =
            std::clamp<std::int32_t>(static_cast<std::int32_t>(std::floor(minimumCellZ)) - 1, 0, maximumGridIndex);
        const std::int32_t maximumGridZ =
            std::clamp<std::int32_t>(static_cast<std::int32_t>(std::ceil(maximumCellZ)) + 1, 0, maximumGridIndex);

        const std::uint32_t tileCoordinateMask = (ring.gridSide >> spatialLayout::tiledGrid2DTileDimensionShift) - 1U;
        const ColumnContextSpatialEnvelopeTile* const ringTiles =
            clipmapState.mortonEnvelopeTiles.data() + ringTileOffset;
        const auto floorDivideByEight = [](std::int32_t coordinate) noexcept -> std::int32_t {
            const std::int32_t quotient = coordinate / 8;
            const std::int32_t remainder = coordinate % 8;
            return (remainder < 0) ? (quotient - 1) : quotient;
        };
        const std::int32_t worldStartX = ring.originCellX + minimumGridX;
        const std::int32_t worldEndX = ring.originCellX + maximumGridX;
        const std::int32_t worldStartZ = ring.originCellZ + minimumGridZ;
        const std::int32_t worldEndZ = ring.originCellZ + maximumGridZ;
        const std::int32_t startTileX = floorDivideByEight(worldStartX);
        const std::int32_t endTileX = floorDivideByEight(worldEndX);
        const std::int32_t startTileZ = floorDivideByEight(worldStartZ);
        const std::int32_t endTileZ = floorDivideByEight(worldEndZ);

        float minimumElevation = std::numeric_limits<float>::infinity();
        float maximumElevation = -std::numeric_limits<float>::infinity();
        float maximumUpward = 0.50f;
        float maximumDownward = 0.50f;

        for (std::int32_t tileCoordinateZ = startTileZ; tileCoordinateZ <= endTileZ; ++tileCoordinateZ) {
            const std::uint32_t wrappedTileZ = static_cast<std::uint32_t>(tileCoordinateZ) & tileCoordinateMask;
            const std::uint32_t mortonTileZBits =
                static_cast<std::uint32_t>(spatialLayout::morton2DDilatedNibbleTable[wrappedTileZ]) << 1U;
            const std::uint32_t localStartZ =
                (tileCoordinateZ == startTileZ) ? (static_cast<std::uint32_t>(worldStartZ) & 7U) : 0U;
            const std::uint32_t localEndZ =
                (tileCoordinateZ == endTileZ) ? (static_cast<std::uint32_t>(worldEndZ) & 7U) : 7U;
            const bool coversFullTileZ = (localStartZ == 0U && localEndZ == 7U);
            for (std::int32_t tileCoordinateX = startTileX; tileCoordinateX <= endTileX; ++tileCoordinateX) {
                const std::uint32_t wrappedTileX = static_cast<std::uint32_t>(tileCoordinateX) & tileCoordinateMask;
                const ColumnContextSpatialEnvelopeTile& tile =
                    ringTiles[mortonTileZBits | spatialLayout::morton2DDilatedNibbleTable[wrappedTileX]];
                const std::uint32_t localStartX =
                    (tileCoordinateX == startTileX) ? (static_cast<std::uint32_t>(worldStartX) & 7U) : 0U;
                const std::uint32_t localEndX =
                    (tileCoordinateX == endTileX) ? (static_cast<std::uint32_t>(worldEndX) & 7U) : 7U;
                if (coversFullTileZ && localStartX == 0U && localEndX == 7U) {
                    minimumElevation = std::min(minimumElevation, tile.tileMinimumElevationMeters);
                    maximumElevation = std::max(maximumElevation, tile.tileMaximumElevationMeters);
                    maximumUpward = std::max(maximumUpward, tile.tileMaximumUpwardMarginMeters);
                    maximumDownward = std::max(maximumDownward, tile.tileMaximumDownwardMarginMeters);
                    continue;
                }
                for (std::uint32_t localZ = localStartZ; localZ <= localEndZ; ++localZ) {
                    const std::uint32_t rowOffset = localZ << spatialLayout::tiledGrid2DTileDimensionShift;
                    for (std::uint32_t localX = localStartX; localX <= localEndX; ++localX) {
                        const std::uint32_t cellOffset = rowOffset | localX;
                        const float columnElevation = tile.surfaceElevationsMeters[cellOffset];
                        minimumElevation = std::min(minimumElevation, columnElevation);
                        maximumElevation = std::max(maximumElevation, columnElevation);
                        maximumUpward = std::max(maximumUpward, tile.upwardMarginsMeters[cellOffset]);
                        maximumDownward = std::max(maximumDownward, tile.downwardMarginsMeters[cellOffset]);
                    }
                }
            }
        }
        minimumElevationMetersOut = minimumElevation;
        maximumElevationMetersOut = maximumElevation;
        upwardMarginMetersOut = maximumUpward;
        downwardMarginMetersOut = maximumDownward;
        return std::isfinite(minimumElevation) && std::isfinite(maximumElevation);
    };
    const std::uint32_t startRingIndex = std::min(clipmapState.minimumValidRingIndex, sparseSdfClipmapRingCount - 1U);
    const std::uint32_t endRingCount =
        std::clamp(clipmapState.maximumValidRingCount, startRingIndex + 1U, sparseSdfClipmapRingCount);
    for (std::uint32_t ringIndex = startRingIndex; ringIndex < endRingCount; ++ringIndex) {
        const bool isLastRing = (ringIndex + 1U == endRingCount);
        if (queryRing(clipmapState.rings[ringIndex], isLastRing)) {
            return;
        }
    }
    minimumElevationMetersOut = -1000.0f;
    maximumElevationMetersOut = 1000.0f;
    upwardMarginMetersOut = 12.0f;
    downwardMarginMetersOut = 12.0f;
}

[[nodiscard]] inline float sampleColumnContextCenterSurfaceElevationMeters(
    const ColumnContextClipmapState& clipmapState, float chartEastMeters, float chartSouthMeters) noexcept {
    float minimumElevation = 0.0f;
    float maximumElevation = 0.0f;
    float unusedUpward = 0.0f;
    float unusedDownward = 0.0f;
    queryColumnContextElevationEnvelopeMeters(clipmapState, chartEastMeters, chartEastMeters, chartSouthMeters,
                                              chartSouthMeters, minimumElevation, maximumElevation, unusedUpward,
                                              unusedDownward);
    return 0.5f * (minimumElevation + maximumElevation);
}

} // namespace derivean::terrain::sparseSdf
