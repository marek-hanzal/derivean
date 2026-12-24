#pragma once

#include "surface-flow-patch/schema/PatchOceanWaveForcingState.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <vector>

namespace derivean::engine::surfaceFlowPatch::detail {

inline constexpr float wetConnectivityMinimumDepthMeters = 0.05f;

struct CachedWaveExposureTopology {
    std::uint32_t gridSideCells = 0U;
    bool hasWaveDirection = false;
    double projectedEast = 0.0;
    double projectedSouth = 0.0;
    std::vector<std::uint8_t> wetMask;
    std::vector<std::uint8_t> connectedMask;
    std::vector<std::uint32_t> frontierQueue;
    std::vector<float> waveExposureFraction;
};

inline void resolveProjectedWaveDirection(const PatchOceanWaveForcingState& oceanWaveForcing,
                                          const surfaceExplorer::LocalSurfaceFlowSnapshot& snapshot,
                                          bool& hasWaveDirectionOut, double& projectedEastOut,
                                          double& projectedSouthOut) noexcept {
    hasWaveDirectionOut = false;
    projectedEastOut = 0.0;
    projectedSouthOut = 0.0;
    if (!oceanWaveForcing.valid) {
        return;
    }
    const double rawEast = glm::dot(oceanWaveForcing.dominantWaveDirectionUnit, snapshot.eastAxisUnit);
    const double rawSouth = glm::dot(oceanWaveForcing.dominantWaveDirectionUnit, snapshot.southAxisUnit);
    const double tangentLength = std::hypot(rawEast, rawSouth);
    if (std::isfinite(tangentLength) && tangentLength > 1.0e-9) {
        projectedEastOut = rawEast / tangentLength;
        projectedSouthOut = rawSouth / tangentLength;
        hasWaveDirectionOut = true;
    }
}

[[nodiscard]] inline bool matchesCachedWaveExposureTopology(const CachedWaveExposureTopology& cache, std::uint32_t side,
                                                            std::size_t cellCount, bool hasWaveDirection,
                                                            double projectedEast, double projectedSouth,
                                                            const std::vector<float>& mobileDepthMeters) noexcept {
    if (cache.gridSideCells != side || cache.wetMask.size() != cellCount ||
        cache.waveExposureFraction.size() != cellCount || cache.hasWaveDirection != hasWaveDirection ||
        (hasWaveDirection && (cache.projectedEast != projectedEast || cache.projectedSouth != projectedSouth))) {
        return false;
    }
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto wetFlag =
            static_cast<std::uint8_t>(mobileDepthMeters[cellIndex] > wetConnectivityMinimumDepthMeters);
        if (cache.wetMask[cellIndex] != wetFlag) {
            return false;
        }
    }
    return true;
}

inline void populateWaveExposureWetMask(const std::vector<float>& mobileDepthMeters, std::size_t cellCount,
                                        std::vector<std::uint8_t>& wetMaskOut) {
    wetMaskOut.resize(cellCount);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        wetMaskOut[cellIndex] =
            static_cast<std::uint8_t>(mobileDepthMeters[cellIndex] > wetConnectivityMinimumDepthMeters);
    }
}

inline void computeOpenOceanConnectivityMaskFromWetMask(std::uint32_t side, const std::vector<std::uint8_t>& wetMask,
                                                        std::vector<std::uint8_t>& connectedMaskOut,
                                                        std::vector<std::uint32_t>& frontierQueue) {
    const std::size_t cellCount = static_cast<std::size_t>(side) * static_cast<std::size_t>(side);
    connectedMaskOut.assign(cellCount, 0U);
    frontierQueue.clear();
    frontierQueue.reserve(cellCount);

    const auto enqueueIfWet = [&](std::uint32_t row, std::uint32_t column) noexcept {
        const std::size_t cellIndex = static_cast<std::size_t>(row) * side + column;
        if (connectedMaskOut[cellIndex] == 0U && wetMask[cellIndex] != 0U) {
            connectedMaskOut[cellIndex] = 1U;
            frontierQueue.push_back(static_cast<std::uint32_t>(cellIndex));
        }
    };
    for (std::uint32_t slot = 0U; slot < side; ++slot) {
        enqueueIfWet(0U, slot);
        enqueueIfWet(side - 1U, slot);
        enqueueIfWet(slot, 0U);
        enqueueIfWet(slot, side - 1U);
    }
    for (std::size_t readCursor = 0U; readCursor < frontierQueue.size(); ++readCursor) {
        const std::uint32_t currentIndex = frontierQueue[readCursor];
        const std::uint32_t row = currentIndex / side;
        const std::uint32_t column = currentIndex % side;
        if (column > 0U) {
            enqueueIfWet(row, column - 1U);
        }
        if (column + 1U < side) {
            enqueueIfWet(row, column + 1U);
        }
        if (row > 0U) {
            enqueueIfWet(row - 1U, column);
        }
        if (row + 1U < side) {
            enqueueIfWet(row + 1U, column);
        }
    }
}

} // namespace derivean::engine::surfaceFlowPatch::detail
