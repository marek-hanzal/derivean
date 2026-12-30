#pragma once

#include "sparse-sdf/schema/ColumnContextClipmapState.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <limits>

namespace derivean::render::sparseSdf {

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
        const float minimumCellX = minimumEastMeters / ring.cellSpacingMeters - static_cast<float>(ring.originCellX);
        const float maximumCellX = maximumEastMeters / ring.cellSpacingMeters - static_cast<float>(ring.originCellX);
        const float minimumCellZ = minimumSouthMeters / ring.cellSpacingMeters - static_cast<float>(ring.originCellZ);
        const float maximumCellZ = maximumSouthMeters / ring.cellSpacingMeters - static_cast<float>(ring.originCellZ);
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
        float maximumUpward = 1.75f;
        float maximumDownward = 1.75f;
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
    for (std::uint32_t ringIndex = 0U; ringIndex < sparseSdfClipmapRingCount; ++ringIndex) {
        const bool isLastRing = (ringIndex + 1U == sparseSdfClipmapRingCount);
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

// Bilinear solid-bed elevation + chart normal lookup directly from the unified CPU ColumnContextClipmap mirror
// (used to seat near-field ArchetypeInstanceRenderer micro-clutter with zero extra heightfield evaluation).
[[nodiscard]] inline bool sampleColumnContextBilinearSurfaceSupport(const ColumnContextClipmapState& clipmapState,
                                                                    double chartEastMeters, double chartSouthMeters,
                                                                    double& elevationMetersOut,
                                                                    glm::vec3& chartNormalUnitOut) noexcept {
    if (!clipmapState.initialized || clipmapState.cpuCells.empty()) {
        return false;
    }
    for (std::uint32_t ringIndex = 0U; ringIndex < sparseSdfClipmapRingCount; ++ringIndex) {
        const ToroidalClipmapRingState& ring = clipmapState.rings[ringIndex];
        if (!ring.initialized || ring.gridSide < 2U) {
            continue;
        }
        const double localX =
            chartEastMeters / static_cast<double>(ring.cellSpacingMeters) - static_cast<double>(ring.originCellX);
        const double localZ =
            chartSouthMeters / static_cast<double>(ring.cellSpacingMeters) - static_cast<double>(ring.originCellZ);
        const double maxValid = static_cast<double>(ring.gridSide - 2U);
        const bool isLastRing = (ringIndex + 1U == sparseSdfClipmapRingCount);
        if (!isLastRing && (localX < 1.0 || localZ < 1.0 || localX >= maxValid || localZ >= maxValid)) {
            continue;
        }
        const double clampedX = std::clamp(localX, 0.0, static_cast<double>(ring.gridSide) - 1.001);
        const double clampedZ = std::clamp(localZ, 0.0, static_cast<double>(ring.gridSide) - 1.001);
        const auto baseX = static_cast<std::int32_t>(std::floor(clampedX));
        const auto baseZ = static_cast<std::int32_t>(std::floor(clampedZ));
        const double fractionX = std::clamp(clampedX - static_cast<double>(baseX), 0.0, 1.0);
        const double fractionZ = std::clamp(clampedZ - static_cast<double>(baseZ), 0.0, 1.0);
        const std::uint32_t mask = ring.gridSide - 1U;
        const auto sampleElevation = [&](std::int32_t offsetX, std::int32_t offsetZ) noexcept -> double {
            const std::uint32_t wrapX = static_cast<std::uint32_t>(ring.originCellX + offsetX) & mask;
            const std::uint32_t wrapZ = static_cast<std::uint32_t>(ring.originCellZ + offsetZ) & mask;
            return static_cast<double>(
                clipmapState.cpuCells[ring.bufferBaseCellOffset + wrapZ * ring.gridSide + wrapX].elevationAndWater.x);
        };
        const double height00 = sampleElevation(baseX, baseZ);
        const double height10 = sampleElevation(baseX + 1, baseZ);
        const double height01 = sampleElevation(baseX, baseZ + 1);
        const double height11 = sampleElevation(baseX + 1, baseZ + 1);
        const double top = height00 + (height10 - height00) * fractionX;
        const double bottom = height01 + (height11 - height01) * fractionX;
        elevationMetersOut = top + (bottom - top) * fractionZ;
        const double slopeEast =
            ((height10 - height00) * (1.0 - fractionZ) + (height11 - height01) * fractionZ) / ring.cellSpacingMeters;
        const double slopeSouth =
            ((height01 - height00) * (1.0 - fractionX) + (height11 - height10) * fractionX) / ring.cellSpacingMeters;
        chartNormalUnitOut =
            glm::normalize(glm::vec3{static_cast<float>(-slopeEast), 1.0f, static_cast<float>(-slopeSouth)});
        return std::isfinite(elevationMetersOut);
    }
    return false;
}

} // namespace derivean::render::sparseSdf
