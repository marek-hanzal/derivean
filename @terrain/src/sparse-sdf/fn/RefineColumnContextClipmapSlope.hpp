#pragma once

#include "branchless-math/fn/BranchlessSelection.hpp"
#include "branchless-math/fn/CompilerAssumptions.hpp"
#include "sparse-sdf/fn/ColumnContextSpatialEnvelopeHelpers.hpp"
#include "sparse-sdf/schema/ColumnContextClipmapState.hpp"
#include "spatial-layout/fn/MortonCode2D.hpp"
#include "spatial-layout/fn/TiledLayout2D.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <span>

namespace derivean::terrain::sparseSdf {

// Refines localSlopeGradient and overhang culling margins from central differences in logical grid coordinates ONLY
// for solid-dirty cells and their immediate 4-neighbors, clamping at ring boundaries so finite differences never wrap
// across opposite edges of a toroidal ring. Hoists planar 8x8 Morton-tiled elevation pointers and a 10-float padded
// tile row per 8-cell span so neighbors read branch-free from L1-resident elevation planes (64 KiB/ring vs 3.0 MiB).
inline void refineColumnContextRingSlopes(
    ColumnContextClipmapState& clipmapState, const ToroidalClipmapRingState& ring, std::int32_t targetOriginX,
    std::int32_t targetOriginZ, std::span<const std::array<std::uint64_t, 2U>> solidDirtyRowColumnMasks,
    std::span<std::array<std::uint64_t, 2U>> uploadDirtyRowColumnMasksInOut) noexcept {
    const std::uint32_t side = ring.gridSide;
    if (side < spatialLayout::tiledGrid2DTileDimension || !std::has_single_bit(side)) {
        return;
    }
    engine::branchlessMath::assumePowerOfTwoUint32(side);
    engine::branchlessMath::assumeCondition(side >= spatialLayout::tiledGrid2DTileDimension);
    const std::uint32_t mask = side - 1U;
    const std::uint32_t tileMask = (side >> spatialLayout::tiledGrid2DTileDimensionShift) - 1U;
    const std::uint32_t ringTileOffset = ring.bufferBaseCellOffset >> spatialLayout::tiledGrid2DCellsPerTileShift;
    const std::span<ColumnContextSpatialEnvelopeTile> ringTiles{
        clipmapState.mortonEnvelopeTiles.data() + ringTileOffset, sparseSdfClipmapEnvelopeTilesPerRing};
    auto* const ringCpuCells = clipmapState.cpuCells.data() + ring.bufferBaseCellOffset;
    std::array<std::uint64_t, 4U> modifiedEnvelopeTileMasks{};

    const auto isCellSolidDirty = [&](std::uint32_t wrappedX, std::uint32_t wrappedZ) noexcept -> bool {
        return ((solidDirtyRowColumnMasks[wrappedZ][wrappedX >> 6U] >> (wrappedX & 63U)) & 1ULL) != 0ULL;
    };

    for (std::uint32_t localZ = 0U; localZ < side; ++localZ) {
        const std::uint32_t previousLocalZ = localZ > 0U ? (localZ - 1U) : 0U;
        const std::uint32_t nextLocalZ = (localZ + 1U < side) ? (localZ + 1U) : (side - 1U);
        const std::uint32_t wrapZ =
            static_cast<std::uint32_t>(targetOriginZ + static_cast<std::int32_t>(localZ)) & mask;
        const std::uint32_t wrappedPreviousZ =
            static_cast<std::uint32_t>(targetOriginZ + static_cast<std::int32_t>(previousLocalZ)) & mask;
        const std::uint32_t wrappedNextZ =
            static_cast<std::uint32_t>(targetOriginZ + static_cast<std::int32_t>(nextLocalZ)) & mask;
        const std::uint64_t centerRowDirtyMaskLow = solidDirtyRowColumnMasks[wrapZ][0U];
        const std::uint64_t centerRowDirtyMaskHigh = solidDirtyRowColumnMasks[wrapZ][1U];
        const bool anyRowDirty =
            (centerRowDirtyMaskLow | centerRowDirtyMaskHigh | solidDirtyRowColumnMasks[wrappedPreviousZ][0U] |
             solidDirtyRowColumnMasks[wrappedPreviousZ][1U] | solidDirtyRowColumnMasks[wrappedNextZ][0U] |
             solidDirtyRowColumnMasks[wrappedNextZ][1U]) != 0ULL;
        if (!anyRowDirty) {
            continue;
        }
        const bool entireCenterRowDirty = (centerRowDirtyMaskLow & centerRowDirtyMaskHigh) == ~0ULL;
        const float spanZ = static_cast<float>(nextLocalZ - previousLocalZ) * ring.cellSpacingMeters;
        const float doubleSpacingMeters = 2.0f * ring.cellSpacingMeters;
        const std::uint32_t centerTileZBits =
            static_cast<std::uint32_t>(spatialLayout::morton2DDilatedNibbleTable[wrapZ >> 3U]) << 1U;
        const std::uint32_t previousTileZBits =
            static_cast<std::uint32_t>(spatialLayout::morton2DDilatedNibbleTable[wrappedPreviousZ >> 3U]) << 1U;
        const std::uint32_t nextTileZBits =
            static_cast<std::uint32_t>(spatialLayout::morton2DDilatedNibbleTable[wrappedNextZ >> 3U]) << 1U;
        const std::uint32_t centerLocalRowOffset = (wrapZ & 7U) << 3U;
        const std::uint32_t previousLocalRowOffset = (wrappedPreviousZ & 7U) << 3U;
        const std::uint32_t nextLocalRowOffset = (wrappedNextZ & 7U) << 3U;
        auto* const rowCpuCells = ringCpuCells + wrapZ * side;

        std::uint32_t localX = 0U;
        while (localX < side) {
            const std::uint32_t firstWrapX =
                static_cast<std::uint32_t>(targetOriginX + static_cast<std::int32_t>(localX)) & mask;
            const std::uint32_t tileX = firstWrapX >> 3U;
            const std::uint32_t startIntraX = firstWrapX & 7U;
            const std::uint32_t spanEndLocalX = std::min(side, localX + (8U - startIntraX));

            const std::uint32_t centerTileXBits = spatialLayout::morton2DDilatedNibbleTable[tileX];
            const std::uint32_t centerTileIndex = centerTileZBits | centerTileXBits;
            ColumnContextSpatialEnvelopeTile& centerTile = ringTiles[centerTileIndex];
            const float* const centerElevationRow = centerTile.surfaceElevationsMeters.data() + centerLocalRowOffset;
            const float* const northElevationRow =
                ringTiles[previousTileZBits | centerTileXBits].surfaceElevationsMeters.data() + previousLocalRowOffset;
            const float* const southElevationRow =
                ringTiles[nextTileZBits | centerTileXBits].surfaceElevationsMeters.data() + nextLocalRowOffset;

            std::array<float, 10U> paddedElevationRow{};
            paddedElevationRow[0U] =
                ringTiles[centerTileZBits | spatialLayout::morton2DDilatedNibbleTable[(tileX - 1U) & tileMask]]
                    .surfaceElevationsMeters[centerLocalRowOffset | 7U];
            std::memcpy(paddedElevationRow.data() + 1U, centerElevationRow, 8U * sizeof(float));
            paddedElevationRow[9U] =
                ringTiles[centerTileZBits | spatialLayout::morton2DDilatedNibbleTable[(tileX + 1U) & tileMask]]
                    .surfaceElevationsMeters[centerLocalRowOffset];
            if (localX == 0U) {
                paddedElevationRow[startIntraX] = paddedElevationRow[startIntraX + 1U];
            }
            if (spanEndLocalX == side) {
                const std::uint32_t lastIntraX = startIntraX + (spanEndLocalX - localX) - 1U;
                paddedElevationRow[lastIntraX + 2U] = paddedElevationRow[lastIntraX + 1U];
            }

            float* const upwardMarginRow = centerTile.upwardMarginsMeters.data() + centerLocalRowOffset;
            float* const downwardMarginRow = centerTile.downwardMarginsMeters.data() + centerLocalRowOffset;
            bool tileMarginsMutated = false;

            for (std::uint32_t intraX = startIntraX; localX < spanEndLocalX; ++localX, ++intraX) {
                const std::uint32_t wrapX = (tileX << 3U) | intraX;
                if (!entireCenterRowDirty) {
                    const std::uint32_t previousLocalX = localX > 0U ? (localX - 1U) : 0U;
                    const std::uint32_t nextLocalX = (localX + 1U < side) ? (localX + 1U) : (side - 1U);
                    const std::uint32_t wrappedPreviousX =
                        static_cast<std::uint32_t>(targetOriginX + static_cast<std::int32_t>(previousLocalX)) & mask;
                    const std::uint32_t wrappedNextX =
                        static_cast<std::uint32_t>(targetOriginX + static_cast<std::int32_t>(nextLocalX)) & mask;
                    if (!isCellSolidDirty(wrapX, wrapZ) && !isCellSolidDirty(wrappedPreviousX, wrapZ) &&
                        !isCellSolidDirty(wrappedNextX, wrapZ) && !isCellSolidDirty(wrapX, wrappedPreviousZ) &&
                        !isCellSolidDirty(wrapX, wrappedNextZ)) {
                        continue;
                    }
                }
                const float spanX = engine::branchlessMath::selectBranchlessFloat(
                    (localX == 0U) | (localX + 1U == side), ring.cellSpacingMeters, doubleSpacingMeters);
                const float elevationWest = paddedElevationRow[intraX];
                const float elevationEast = paddedElevationRow[intraX + 2U];
                const float elevationNorth = northElevationRow[intraX];
                const float elevationSouth = southElevationRow[intraX];
                const float gradientMagnitude =
                    std::hypot((elevationEast - elevationWest) / spanX, (elevationSouth - elevationNorth) / spanZ);
                auto& centerSlope = rowCpuCells[wrapX].elevationAndWater.w;
                if (gradientMagnitude > centerSlope) {
                    centerSlope = gradientMagnitude;
                    uploadDirtyRowColumnMasksInOut[wrapZ][wrapX >> 6U] |= (1ULL << (wrapX & 63U));
                }
                if (gradientMagnitude > 0.25f) {
                    const float slopeBoost =
                        engine::branchlessMath::clampBranchlessFloat((gradientMagnitude - 0.25f) / 0.60f, 0.0f, 1.0f);
                    const float targetUpward = 2.0f + 4.5f * slopeBoost;
                    const float targetDownward = 2.0f + 7.5f * slopeBoost;
                    const float currentUpward = upwardMarginRow[intraX];
                    const float currentDownward = downwardMarginRow[intraX];
                    const bool upwardIncreased = targetUpward > currentUpward;
                    const bool downwardIncreased = targetDownward > currentDownward;
                    upwardMarginRow[intraX] =
                        engine::branchlessMath::selectBranchlessFloat(upwardIncreased, targetUpward, currentUpward);
                    downwardMarginRow[intraX] = engine::branchlessMath::selectBranchlessFloat(
                        downwardIncreased, targetDownward, currentDownward);
                    tileMarginsMutated = engine::branchlessMath::anyConditionBranchless(
                        tileMarginsMutated, upwardIncreased, downwardIncreased);
                }
            }
            if (tileMarginsMutated) {
                markColumnContextEnvelopeTileDirty(modifiedEnvelopeTileMasks, centerTileIndex);
            }
        }
    }
    refreshDirtyColumnContextEnvelopeTileSummaries(ringTiles, modifiedEnvelopeTileMasks);
}

} // namespace derivean::terrain::sparseSdf
