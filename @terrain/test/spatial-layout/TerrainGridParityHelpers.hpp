#pragma once

#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/fn/ColumnContextSpatialEnvelopeHelpers.hpp"
#include "sparse-sdf/fn/UpdateColumnContextClipmap.hpp"
#include "sparse-sdf/schema/ColumnContextClipmapState.hpp"
#include "spatial-layout/fn/MortonCode2D.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <span>
#include <vector>

namespace derivean::terrain::test {

struct RowMajorClipmapReferenceState {
    std::vector<sparseSdf::GpuColumnContextCell> cpuCells;
    std::vector<float> upwardMarginsMeters;
    std::vector<float> downwardMarginsMeters;
};

[[nodiscard]] inline float evaluateDeterministicHeightMeters(std::int32_t worldCellX, std::int32_t worldCellZ,
                                                             float cellSpacingMeters) noexcept {
    const float eastMeters = static_cast<float>(worldCellX) * cellSpacingMeters;
    const float southMeters = static_cast<float>(worldCellZ) * cellSpacingMeters;
    const float broadRidge = 42.0f * std::sin(eastMeters * 0.017f) * std::cos(southMeters * 0.013f);
    const float steepEscarpment = 18.0f * std::sin((eastMeters + southMeters) * 0.071f);
    const float fineUndulation = 4.5f * std::cos(eastMeters * 0.23f - southMeters * 0.19f);
    return broadRidge + steepEscarpment + fineUndulation;
}

inline void populateSyntheticClipmapFixture(sparseSdf::ColumnContextClipmapState& clipmapState,
                                            RowMajorClipmapReferenceState& referenceState) {
    sparseSdf::resetColumnContextClipmap(clipmapState);
    referenceState.cpuCells.resize(sparseSdf::sparseSdfClipmapTotalCellCount);
    referenceState.upwardMarginsMeters.assign(sparseSdf::sparseSdfClipmapTotalCellCount, 2.0f);
    referenceState.downwardMarginsMeters.assign(sparseSdf::sparseSdfClipmapTotalCellCount, 2.0f);

    for (std::uint32_t ringIndex = 0U; ringIndex < sparseSdf::sparseSdfClipmapRingCount; ++ringIndex) {
        auto& ring = clipmapState.rings[ringIndex];
        ring.originCellX = -static_cast<std::int32_t>(ring.gridSide / 2U) + static_cast<std::int32_t>(ringIndex * 7U);
        ring.originCellZ = -static_cast<std::int32_t>(ring.gridSide / 2U) - static_cast<std::int32_t>(ringIndex * 5U);
        ring.initialized = true;
        const std::uint32_t side = ring.gridSide;
        const std::uint32_t mask = side - 1U;
        const std::uint32_t ringTileOffset = sparseSdf::computeColumnContextEnvelopeRingTileOffset(ringIndex);
        const std::span<sparseSdf::ColumnContextSpatialEnvelopeTile> ringTiles{
            clipmapState.mortonEnvelopeTiles.data() + ringTileOffset, sparseSdf::sparseSdfClipmapEnvelopeTilesPerRing};

        for (std::uint32_t localZ = 0U; localZ < side; ++localZ) {
            const std::int32_t worldZ = ring.originCellZ + static_cast<std::int32_t>(localZ);
            const std::uint32_t wrapZ = static_cast<std::uint32_t>(worldZ) & mask;
            const std::uint32_t tileZBits =
                static_cast<std::uint32_t>(spatialLayout::morton2DDilatedNibbleTable[wrapZ >> 3U]) << 1U;
            const std::uint32_t intraRowOffset = (wrapZ & 7U) << 3U;
            for (std::uint32_t localX = 0U; localX < side; ++localX) {
                const std::int32_t worldX = ring.originCellX + static_cast<std::int32_t>(localX);
                const std::uint32_t wrapX = static_cast<std::uint32_t>(worldX) & mask;
                const std::uint32_t rowMajorSlot = ring.bufferBaseCellOffset + wrapZ * side + wrapX;
                const std::uint32_t tileIndex = tileZBits | spatialLayout::morton2DDilatedNibbleTable[wrapX >> 3U];
                const std::uint32_t intraCell = intraRowOffset | (wrapX & 7U);
                const float elevationMeters = evaluateDeterministicHeightMeters(worldX, worldZ, ring.cellSpacingMeters);
                const float initialSlope = 0.08f + 0.02f * static_cast<float>((localX + localZ) & 7U);
                const float upwardMargin = 2.0f + 0.15f * static_cast<float>((localX * 3U + localZ) & 15U);
                const float downwardMargin = 2.5f + 0.20f * static_cast<float>((localX + localZ * 5U) & 15U);

                sparseSdf::GpuColumnContextCell cell{};
                cell.elevationAndWater = {elevationMeters, elevationMeters, elevationMeters, initialSlope};
                cell.axesChartVectors = {0.8f, 0.6f, -0.6f, 0.8f};
                cell.fluidWaveAndFlow = {0.25f, 4.0f, 0.5f, -0.5f};

                clipmapState.cpuCells[rowMajorSlot] = cell;
                auto& tile = ringTiles[tileIndex];
                tile.surfaceElevationsMeters[intraCell] = elevationMeters;
                tile.upwardMarginsMeters[intraCell] = upwardMargin;
                tile.downwardMarginsMeters[intraCell] = downwardMargin;

                referenceState.cpuCells[rowMajorSlot] = cell;
                referenceState.upwardMarginsMeters[rowMajorSlot] = upwardMargin;
                referenceState.downwardMarginsMeters[rowMajorSlot] = downwardMargin;
            }
        }
        for (sparseSdf::ColumnContextSpatialEnvelopeTile& tile : ringTiles) {
            sparseSdf::refreshColumnContextSpatialEnvelopeTileSummary(tile);
        }
    }
}

inline void refineColumnContextRingSlopesRowMajorReference(
    RowMajorClipmapReferenceState& referenceState, const sparseSdf::ToroidalClipmapRingState& ring,
    std::int32_t targetOriginX, std::int32_t targetOriginZ,
    std::span<const std::array<std::uint64_t, 2U>> solidDirtyRowColumnMasks,
    std::span<std::array<std::uint64_t, 2U>> uploadDirtyRowColumnMasksInOut) noexcept {
    const std::uint32_t side = ring.gridSide;
    const std::uint32_t mask = side - 1U;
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
        if ((solidDirtyRowColumnMasks[wrapZ][0U] | solidDirtyRowColumnMasks[wrapZ][1U] |
             solidDirtyRowColumnMasks[wrappedPreviousZ][0U] | solidDirtyRowColumnMasks[wrappedPreviousZ][1U] |
             solidDirtyRowColumnMasks[wrappedNextZ][0U] | solidDirtyRowColumnMasks[wrappedNextZ][1U]) == 0ULL) {
            continue;
        }
        const float spanZ = static_cast<float>(nextLocalZ - previousLocalZ) * ring.cellSpacingMeters;
        for (std::uint32_t localX = 0U; localX < side; ++localX) {
            const std::uint32_t wrapX =
                static_cast<std::uint32_t>(targetOriginX + static_cast<std::int32_t>(localX)) & mask;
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
            const float spanX = static_cast<float>(nextLocalX - previousLocalX) * ring.cellSpacingMeters;
            const float elevationWest =
                referenceState.cpuCells[ring.bufferBaseCellOffset + wrapZ * side + wrappedPreviousX]
                    .elevationAndWater.x;
            const float elevationEast =
                referenceState.cpuCells[ring.bufferBaseCellOffset + wrapZ * side + wrappedNextX].elevationAndWater.x;
            const float elevationNorth =
                referenceState.cpuCells[ring.bufferBaseCellOffset + wrappedPreviousZ * side + wrapX]
                    .elevationAndWater.x;
            const float elevationSouth =
                referenceState.cpuCells[ring.bufferBaseCellOffset + wrappedNextZ * side + wrapX].elevationAndWater.x;
            const float gradientMagnitude =
                std::hypot((elevationEast - elevationWest) / spanX, (elevationSouth - elevationNorth) / spanZ);
            const std::uint32_t slot = ring.bufferBaseCellOffset + wrapZ * side + wrapX;
            auto& centerSlope = referenceState.cpuCells[slot].elevationAndWater.w;
            if (gradientMagnitude > centerSlope) {
                centerSlope = gradientMagnitude;
                uploadDirtyRowColumnMasksInOut[wrapZ][wrapX >> 6U] |= (1ULL << (wrapX & 63U));
            }
            if (gradientMagnitude > 0.25f) {
                const float slopeBoost = std::clamp((gradientMagnitude - 0.25f) / 0.60f, 0.0f, 1.0f);
                referenceState.upwardMarginsMeters[slot] =
                    std::max(referenceState.upwardMarginsMeters[slot], 2.0f + 4.5f * slopeBoost);
                referenceState.downwardMarginsMeters[slot] =
                    std::max(referenceState.downwardMarginsMeters[slot], 2.0f + 7.5f * slopeBoost);
            }
        }
    }
}

inline void queryColumnContextElevationEnvelopeRowMajorReference(
    const sparseSdf::ColumnContextClipmapState& clipmapLayout, const RowMajorClipmapReferenceState& referenceState,
    float minimumEastMeters, float maximumEastMeters, float minimumSouthMeters, float maximumSouthMeters,
    float& minimumElevationMetersOut, float& maximumElevationMetersOut, float& upwardMarginMetersOut,
    float& downwardMarginMetersOut) noexcept {
    const auto queryRing = [&](const sparseSdf::ToroidalClipmapRingState& ring, bool allowBoundaryClamp) noexcept {
        if (!ring.initialized || referenceState.cpuCells.empty()) {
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
        const std::uint32_t mask = ring.gridSide - 1U;
        float minimumElevation = std::numeric_limits<float>::infinity();
        float maximumElevation = -std::numeric_limits<float>::infinity();
        float maximumUpward = 0.50f;
        float maximumDownward = 0.50f;
        for (std::int32_t gridIndexZ = minimumGridZ; gridIndexZ <= maximumGridZ; ++gridIndexZ) {
            const std::uint32_t wrapZ = static_cast<std::uint32_t>(ring.originCellZ + gridIndexZ) & mask;
            const std::uint32_t rowBase = ring.bufferBaseCellOffset + wrapZ * ring.gridSide;
            for (std::int32_t gridIndexX = minimumGridX; gridIndexX <= maximumGridX; ++gridIndexX) {
                const std::uint32_t wrapX = static_cast<std::uint32_t>(ring.originCellX + gridIndexX) & mask;
                const std::uint32_t slot = rowBase + wrapX;
                const float columnElevation = referenceState.cpuCells[slot].elevationAndWater.x;
                minimumElevation = std::min(minimumElevation, columnElevation);
                maximumElevation = std::max(maximumElevation, columnElevation);
                maximumUpward = std::max(maximumUpward, referenceState.upwardMarginsMeters[slot]);
                maximumDownward = std::max(maximumDownward, referenceState.downwardMarginsMeters[slot]);
            }
        }
        minimumElevationMetersOut = minimumElevation;
        maximumElevationMetersOut = maximumElevation;
        upwardMarginMetersOut = maximumUpward;
        downwardMarginMetersOut = maximumDownward;
        return std::isfinite(minimumElevation) && std::isfinite(maximumElevation);
    };
    const std::uint32_t startRingIndex =
        std::min(clipmapLayout.minimumValidRingIndex, sparseSdf::sparseSdfClipmapRingCount - 1U);
    const std::uint32_t endRingCount =
        std::clamp(clipmapLayout.maximumValidRingCount, startRingIndex + 1U, sparseSdf::sparseSdfClipmapRingCount);
    for (std::uint32_t ringIndex = startRingIndex; ringIndex < endRingCount; ++ringIndex) {
        if (queryRing(clipmapLayout.rings[ringIndex], ringIndex + 1U == endRingCount)) {
            return;
        }
    }
    minimumElevationMetersOut = -1000.0f;
    maximumElevationMetersOut = 1000.0f;
    upwardMarginMetersOut = 12.0f;
    downwardMarginMetersOut = 12.0f;
}

} // namespace derivean::terrain::test
