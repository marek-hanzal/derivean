#pragma once

#include "sparse-sdf/schema/ColumnContextClipmapState.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <span>

namespace derivean::terrain::sparseSdf {

// Refines localSlopeGradient and overhang culling margins from central differences in logical grid coordinates ONLY
// for solid-dirty cells and their immediate 4-neighbors, clamping at ring boundaries so finite differences never wrap
// across opposite edges of a toroidal ring and keeping 2D sub-span dirty upload masks tight.
inline void refineColumnContextRingSlopes(
    ColumnContextClipmapState& clipmapState, const ToroidalClipmapRingState& ring, std::int32_t targetOriginX,
    std::int32_t targetOriginZ, std::span<const std::array<std::uint64_t, 2U>> solidDirtyRowColumnMasks,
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
        const bool anyRowDirty =
            (solidDirtyRowColumnMasks[wrapZ][0U] | solidDirtyRowColumnMasks[wrapZ][1U] |
             solidDirtyRowColumnMasks[wrappedPreviousZ][0U] | solidDirtyRowColumnMasks[wrappedPreviousZ][1U] |
             solidDirtyRowColumnMasks[wrappedNextZ][0U] | solidDirtyRowColumnMasks[wrappedNextZ][1U]) != 0ULL;
        if (!anyRowDirty) {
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
                clipmapState.cpuCells[ring.bufferBaseCellOffset + wrapZ * side + wrappedPreviousX].elevationAndWater.x;
            const float elevationEast =
                clipmapState.cpuCells[ring.bufferBaseCellOffset + wrapZ * side + wrappedNextX].elevationAndWater.x;
            const float elevationNorth =
                clipmapState.cpuCells[ring.bufferBaseCellOffset + wrappedPreviousZ * side + wrapX].elevationAndWater.x;
            const float elevationSouth =
                clipmapState.cpuCells[ring.bufferBaseCellOffset + wrappedNextZ * side + wrapX].elevationAndWater.x;
            const float gradientMagnitude =
                std::hypot((elevationEast - elevationWest) / spanX, (elevationSouth - elevationNorth) / spanZ);
            const std::uint32_t slot = ring.bufferBaseCellOffset + wrapZ * side + wrapX;
            auto& centerSlope = clipmapState.cpuCells[slot].elevationAndWater.w;
            if (gradientMagnitude > centerSlope) {
                centerSlope = gradientMagnitude;
                uploadDirtyRowColumnMasksInOut[wrapZ][wrapX >> 6U] |= (1ULL << (wrapX & 63U));
            }
            if (gradientMagnitude > 0.25f) {
                const float slopeBoost = std::clamp((gradientMagnitude - 0.25f) / 0.60f, 0.0f, 1.0f);
                clipmapState.cpuUpwardMarginsMeters[slot] =
                    std::max(clipmapState.cpuUpwardMarginsMeters[slot], 2.0f + 4.5f * slopeBoost);
                clipmapState.cpuDownwardMarginsMeters[slot] =
                    std::max(clipmapState.cpuDownwardMarginsMeters[slot], 2.0f + 7.5f * slopeBoost);
            }
        }
    }
}

} // namespace derivean::terrain::sparseSdf
