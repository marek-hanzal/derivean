#pragma once

#include "surface-flow-patch/schema/PatchOceanWaveForcingState.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::surfaceFlowPatch::detail {

inline constexpr float wetConnectivityMinimumDepthMeters = 0.05f;
// Wet/dry hysteresis band preventing single swash cells oscillating around 0.05 m from forcing a 16,384-cell BFS
// every frame: a cached wet cell stays wet until depth < 0.02 m and a cached dry cell stays dry until depth > 0.08 m.
inline constexpr float wetConnectivityDryHysteresisDepthMeters = 0.02f;
inline constexpr float wetConnectivityWetHysteresisDepthMeters = 0.08f;
// Deterministic simulation-time reuse window and shoreline flicker tolerance for cached wave-exposure topology.
inline constexpr double waveExposureCacheMaximumAgeSeconds = 0.25;
inline constexpr double waveExposureCacheMaximumChangedCellFraction = 0.005;

struct CachedWaveExposureTopology {
    bool valid = false;
    std::uint32_t gridSideCells = 0U;
    double cellSpacingMeters = 0.0;
    std::uint64_t worldCrustSeed = 0U;
    glm::dvec3 centerDirectionUnit{0.0, 0.0, 0.0};
    glm::dvec3 eastAxisUnit{0.0, 0.0, 0.0};
    glm::dvec3 southAxisUnit{0.0, 0.0, 0.0};
    double lastComputedSessionElapsedSeconds = 0.0;
    bool hasWaveDirection = false;
    double projectedEast = 0.0;
    double projectedSouth = 0.0;
    std::vector<std::uint8_t> wetMask;
    std::vector<std::uint8_t> connectedMask;
    std::vector<std::uint32_t> frontierQueue;
    std::vector<float> waveExposureFraction;
};

inline void resolveProjectedWaveDirectionForAxes(const PatchOceanWaveForcingState& oceanWaveForcing,
                                                 glm::dvec3 eastAxisUnit, glm::dvec3 southAxisUnit,
                                                 bool& hasWaveDirectionOut, double& projectedEastOut,
                                                 double& projectedSouthOut) noexcept {
    hasWaveDirectionOut = false;
    projectedEastOut = 0.0;
    projectedSouthOut = 0.0;
    if (!oceanWaveForcing.valid) {
        return;
    }
    const double rawEast = glm::dot(oceanWaveForcing.dominantWaveDirectionUnit, eastAxisUnit);
    const double rawSouth = glm::dot(oceanWaveForcing.dominantWaveDirectionUnit, southAxisUnit);
    const double tangentLength = std::hypot(rawEast, rawSouth);
    if (std::isfinite(tangentLength) && tangentLength > 1.0e-9) {
        projectedEastOut = rawEast / tangentLength;
        projectedSouthOut = rawSouth / tangentLength;
        hasWaveDirectionOut = true;
    }
}

inline void resolveProjectedWaveDirection(const PatchOceanWaveForcingState& oceanWaveForcing,
                                          const surfaceExplorer::LocalSurfaceFlowSnapshot& snapshot,
                                          bool& hasWaveDirectionOut, double& projectedEastOut,
                                          double& projectedSouthOut) noexcept {
    resolveProjectedWaveDirectionForAxes(oceanWaveForcing, snapshot.eastAxisUnit, snapshot.southAxisUnit,
                                         hasWaveDirectionOut, projectedEastOut, projectedSouthOut);
}

[[nodiscard]] inline bool matchesCachedWaveExposureTopology(const CachedWaveExposureTopology& cache,
                                                            const surfaceExplorer::LocalSurfaceFlowSnapshot& snapshot,
                                                            std::size_t cellCount, bool hasWaveDirection,
                                                            double projectedEast, double projectedSouth) noexcept {
    if (!cache.valid || cache.gridSideCells != snapshot.gridSideCells || cache.wetMask.size() != cellCount ||
        cache.waveExposureFraction.size() != cellCount || cache.cellSpacingMeters != snapshot.cellSpacingMeters ||
        cache.worldCrustSeed != snapshot.worldCrustSeed || cache.centerDirectionUnit != snapshot.centerDirectionUnit ||
        cache.eastAxisUnit != snapshot.eastAxisUnit || cache.southAxisUnit != snapshot.southAxisUnit ||
        cache.hasWaveDirection != hasWaveDirection ||
        (hasWaveDirection && (cache.projectedEast != projectedEast || cache.projectedSouth != projectedSouth))) {
        return false;
    }
    if (!std::isfinite(snapshot.sessionElapsedSeconds) || !std::isfinite(cache.lastComputedSessionElapsedSeconds)) {
        return false;
    }
    const double elapsedSinceRecomputeSeconds =
        snapshot.sessionElapsedSeconds - cache.lastComputedSessionElapsedSeconds;
    if (!std::isfinite(elapsedSinceRecomputeSeconds) || elapsedSinceRecomputeSeconds < 0.0 ||
        elapsedSinceRecomputeSeconds >= waveExposureCacheMaximumAgeSeconds - 1.0e-9) {
        return false;
    }
    const std::vector<float>& mobileDepthMeters = snapshot.mobileDepthMeters;
    if (elapsedSinceRecomputeSeconds == 0.0) {
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const auto wetFlag =
                static_cast<std::uint8_t>(mobileDepthMeters[cellIndex] > wetConnectivityMinimumDepthMeters);
            if (cache.wetMask[cellIndex] != wetFlag) {
                return false;
            }
        }
        return true;
    }

    const auto maximumToleratedChangedCells =
        static_cast<std::size_t>(static_cast<double>(cellCount) * waveExposureCacheMaximumChangedCellFraction);
    std::size_t changedCellCount = 0U;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const float depthMeters = mobileDepthMeters[cellIndex];
        const bool wasWet = cache.wetMask[cellIndex] != 0U;
        const bool crossedHysteresis = wasWet ? (depthMeters < wetConnectivityDryHysteresisDepthMeters)
                                              : (depthMeters > wetConnectivityWetHysteresisDepthMeters);
        if (crossedHysteresis) {
            ++changedCellCount;
            if (changedCellCount > maximumToleratedChangedCells) {
                return false;
            }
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
