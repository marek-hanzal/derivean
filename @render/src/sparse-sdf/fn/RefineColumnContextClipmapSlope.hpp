#pragma once

#include "sparse-sdf/schema/ColumnContextClipmapState.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <span>

namespace derivean::render::sparseSdf {

// Refines localSlopeGradient and overhang culling margins from central differences in logical grid coordinates,
// clamping at ring boundaries so finite differences never wrap across opposite edges of a toroidal ring.
inline void refineColumnContextRingSlopes(ColumnContextClipmapState& clipmapState, const ToroidalClipmapRingState& ring,
                                          std::int32_t targetOriginX, std::int32_t targetOriginZ,
                                          std::span<const std::uint8_t> dirtyRows) noexcept {
    const std::uint32_t side = ring.gridSide;
    const std::uint32_t mask = side - 1U;
    for (std::uint32_t localZ = 0U; localZ < side; ++localZ) {
        const std::uint32_t wrapZ =
            static_cast<std::uint32_t>(targetOriginZ + static_cast<std::int32_t>(localZ)) & mask;
        if (dirtyRows[wrapZ] == 0U) {
            continue;
        }
        const std::uint32_t previousLocalZ = localZ > 0U ? (localZ - 1U) : 0U;
        const std::uint32_t nextLocalZ = (localZ + 1U < side) ? (localZ + 1U) : (side - 1U);
        const float spanZ = static_cast<float>(nextLocalZ - previousLocalZ) * ring.cellSpacingMeters;
        const std::uint32_t wrappedPreviousZ =
            static_cast<std::uint32_t>(targetOriginZ + static_cast<std::int32_t>(previousLocalZ)) & mask;
        const std::uint32_t wrappedNextZ =
            static_cast<std::uint32_t>(targetOriginZ + static_cast<std::int32_t>(nextLocalZ)) & mask;
        for (std::uint32_t localX = 0U; localX < side; ++localX) {
            const std::uint32_t wrapX =
                static_cast<std::uint32_t>(targetOriginX + static_cast<std::int32_t>(localX)) & mask;
            const std::uint32_t previousLocalX = localX > 0U ? (localX - 1U) : 0U;
            const std::uint32_t nextLocalX = (localX + 1U < side) ? (localX + 1U) : (side - 1U);
            const float spanX = static_cast<float>(nextLocalX - previousLocalX) * ring.cellSpacingMeters;
            const std::uint32_t wrappedPreviousX =
                static_cast<std::uint32_t>(targetOriginX + static_cast<std::int32_t>(previousLocalX)) & mask;
            const std::uint32_t wrappedNextX =
                static_cast<std::uint32_t>(targetOriginX + static_cast<std::int32_t>(nextLocalX)) & mask;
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
            centerSlope = std::max(centerSlope, gradientMagnitude);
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

} // namespace derivean::render::sparseSdf
