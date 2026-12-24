#pragma once

#include "math/fn/Smoothstep.hpp"
#include "matter/fn/MaterialTotals.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::engine::surfaceFlowPatch::detail {

inline constexpr double ambientWaveLowerDepthFraction = 0.40;
inline constexpr double ambientWaveUpperDepthFraction = 0.65;
inline constexpr double ambientWaveRebalanceDepthCapMeters = 4.0;
inline constexpr double ambientWaveBorderTaperStartCells = 1.0;
inline constexpr double ambientWaveBorderTaperEndCells = 6.0;
inline constexpr double ambientWaveRebalanceConvergenceCubicMeters = 1.0e-13;
inline constexpr double ambientWaveMaximumVolumeErrorCubicMeters = 1.0e-12;
inline constexpr std::uint32_t maximumVolumeRebalanceIterations = 24U;

struct AmbientWaveRebalanceEntry {
    std::size_t cellIndex = 0U;
    double areaSquareMeters = 0.0;
    double lowerBoundMeters = 0.0;
    double upperBoundMeters = 0.0;
    double baseShiftFactorMeters = 0.0;
    double interiorBorderTaper = 0.0;
};

[[nodiscard]] inline double evaluateAmbientWaveResidualVolumeCubicMeters(
    std::span<const AmbientWaveRebalanceEntry> entries, std::span<const double> cellElevationDeltasMeters) noexcept {
    world::CompensatedSum residualVolumeSum{};
    for (const AmbientWaveRebalanceEntry& entry : entries) {
        world::accumulate(residualVolumeSum, entry.areaSquareMeters * cellElevationDeltasMeters[entry.cellIndex]);
    }
    return world::combined(residualVolumeSum);
}

inline void runAmbientWaveActiveSetRebalancePass(std::span<const AmbientWaveRebalanceEntry> entries,
                                                 bool applyBorderTaper, std::vector<double>& cellElevationDeltasMeters,
                                                 std::vector<std::uint8_t>& cellActiveForRebalance) noexcept {
    cellActiveForRebalance.resize(entries.size());
    for (std::size_t entryIndex = 0U; entryIndex < entries.size(); ++entryIndex) {
        const double shiftFactor = entries[entryIndex].baseShiftFactorMeters *
                                   (applyBorderTaper ? entries[entryIndex].interiorBorderTaper : 1.0);
        cellActiveForRebalance[entryIndex] = (shiftFactor > 0.0) ? 1U : 0U;
    }
    for (std::uint32_t iteration = 0U; iteration < maximumVolumeRebalanceIterations; ++iteration) {
        world::CompensatedSum residualVolumeSum{};
        world::CompensatedSum weightedActiveAreaSum{};
        for (std::size_t entryIndex = 0U; entryIndex < entries.size(); ++entryIndex) {
            const AmbientWaveRebalanceEntry& entry = entries[entryIndex];
            world::accumulate(residualVolumeSum, entry.areaSquareMeters * cellElevationDeltasMeters[entry.cellIndex]);
            if (cellActiveForRebalance[entryIndex] != 0U) {
                const double shiftFactor =
                    entry.baseShiftFactorMeters * (applyBorderTaper ? entry.interiorBorderTaper : 1.0);
                world::accumulate(weightedActiveAreaSum, entry.areaSquareMeters * shiftFactor);
            }
        }
        const double residualVolumeCubicMeters = world::combined(residualVolumeSum);
        const double weightedActiveAreaCubicMeters = world::combined(weightedActiveAreaSum);
        if (!std::isfinite(residualVolumeCubicMeters) ||
            std::abs(residualVolumeCubicMeters) <= ambientWaveRebalanceConvergenceCubicMeters ||
            !std::isfinite(weightedActiveAreaCubicMeters) || !(weightedActiveAreaCubicMeters > 0.0)) {
            break;
        }
        const double shiftMultiplier = residualVolumeCubicMeters / weightedActiveAreaCubicMeters;
        if (!std::isfinite(shiftMultiplier)) {
            break;
        }
        for (std::size_t entryIndex = 0U; entryIndex < entries.size(); ++entryIndex) {
            if (cellActiveForRebalance[entryIndex] == 0U) {
                continue;
            }
            const AmbientWaveRebalanceEntry& entry = entries[entryIndex];
            const double shiftFactor =
                entry.baseShiftFactorMeters * (applyBorderTaper ? entry.interiorBorderTaper : 1.0);
            const double shiftedDeltaMeters =
                cellElevationDeltasMeters[entry.cellIndex] - shiftMultiplier * shiftFactor;
            if (shiftedDeltaMeters <= entry.lowerBoundMeters) {
                cellElevationDeltasMeters[entry.cellIndex] = entry.lowerBoundMeters;
                cellActiveForRebalance[entryIndex] = 0U;
            } else if (shiftedDeltaMeters >= entry.upperBoundMeters) {
                cellElevationDeltasMeters[entry.cellIndex] = entry.upperBoundMeters;
                cellActiveForRebalance[entryIndex] = 0U;
            } else {
                cellElevationDeltasMeters[entry.cellIndex] = shiftedDeltaMeters;
            }
        }
    }
}

// Performs two-pass capacity-weighted, border-tapered, doubly-bounded active-set volume rebalancing:
// Pass 1 keeps the 2-cell border rim unshifted (exact 0.000 m inter-tile seam continuity); Pass 2 relaxes the border
// taper only if interior capacity saturates. Returns true iff residual volume <= 1e-12 m^3 and all deltas stay bounded.
[[nodiscard]] inline bool rebalanceAmbientWaveElevationDeltas(std::span<const AmbientWaveRebalanceEntry> entries,
                                                              std::vector<double>& cellElevationDeltasMeters) noexcept {
    std::vector<std::uint8_t> cellActiveForRebalance;
    runAmbientWaveActiveSetRebalancePass(entries, true, cellElevationDeltasMeters, cellActiveForRebalance);
    double residualVolumeCubicMeters = evaluateAmbientWaveResidualVolumeCubicMeters(entries, cellElevationDeltasMeters);
    if (!std::isfinite(residualVolumeCubicMeters) ||
        std::abs(residualVolumeCubicMeters) > ambientWaveRebalanceConvergenceCubicMeters) {
        runAmbientWaveActiveSetRebalancePass(entries, false, cellElevationDeltasMeters, cellActiveForRebalance);
        residualVolumeCubicMeters = evaluateAmbientWaveResidualVolumeCubicMeters(entries, cellElevationDeltasMeters);
    }
    if (!std::isfinite(residualVolumeCubicMeters) ||
        std::abs(residualVolumeCubicMeters) > ambientWaveMaximumVolumeErrorCubicMeters) {
        return false;
    }
    for (const AmbientWaveRebalanceEntry& entry : entries) {
        const double deltaMeters = cellElevationDeltasMeters[entry.cellIndex];
        if (!std::isfinite(deltaMeters) || deltaMeters < entry.lowerBoundMeters ||
            deltaMeters > entry.upperBoundMeters) {
            return false;
        }
    }
    return true;
}

} // namespace derivean::engine::surfaceFlowPatch::detail
