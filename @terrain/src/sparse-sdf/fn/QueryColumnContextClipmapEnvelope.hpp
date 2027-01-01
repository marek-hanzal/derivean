#pragma once

#include "sparse-sdf/schema/ColumnContextClipmapState.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>

namespace derivean::terrain::sparseSdf {

// Coarse pre-pass surface height & upward/downward overhang margin envelope query over a brick footprint
// [minimumEastMeters..maximumEastMeters] x [minimumSouthMeters..maximumSouthMeters] used BEFORE allocating brick pool
// slots (zero VRAM wasted on air or deep bedrock).
inline void queryColumnContextElevationEnvelopeMeters(const ColumnContextClipmapState& clipmapState,
                                                      float minimumEastMeters, float maximumEastMeters,
                                                      float minimumSouthMeters, float maximumSouthMeters,
                                                      float& minimumElevationMetersOut,
                                                      float& maximumElevationMetersOut, float& upwardMarginMetersOut,
                                                      float& downwardMarginMetersOut) noexcept {
    const auto queryRing = [&](const ToroidalClipmapRingState& ring, bool allowBoundaryClamp) noexcept -> bool {
        if (!ring.initialized || clipmapState.cpuCells.empty()) {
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
        const std::int32_t minimumGridX = std::clamp<std::int32_t>(
            static_cast<std::int32_t>(std::floor(minimumCellX)) - 1, 0, static_cast<std::int32_t>(ring.gridSide - 1U));
        const std::int32_t maximumGridX = std::clamp<std::int32_t>(
            static_cast<std::int32_t>(std::ceil(maximumCellX)) + 1, 0, static_cast<std::int32_t>(ring.gridSide - 1U));
        const std::int32_t minimumGridZ = std::clamp<std::int32_t>(
            static_cast<std::int32_t>(std::floor(minimumCellZ)) - 1, 0, static_cast<std::int32_t>(ring.gridSide - 1U));
        const std::int32_t maximumGridZ = std::clamp<std::int32_t>(
            static_cast<std::int32_t>(std::ceil(maximumCellZ)) + 1, 0, static_cast<std::int32_t>(ring.gridSide - 1U));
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
                const float columnElevation = clipmapState.cpuCells[slot].elevationAndWater.x;
                minimumElevation = std::min(minimumElevation, columnElevation);
                maximumElevation = std::max(maximumElevation, columnElevation);
                maximumUpward = std::max(maximumUpward, clipmapState.cpuUpwardMarginsMeters[slot]);
                maximumDownward = std::max(maximumDownward, clipmapState.cpuDownwardMarginsMeters[slot]);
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
