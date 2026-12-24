#include "surface-flow-patch/fn/ComputeSnapshotWaveExposureAndFoam.hpp"

#include "math/fn/Smoothstep.hpp"
#include "surface-flow-patch/fn/ComputeSnapshotWaveExposureCache.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {
namespace {

constexpr float upwindCenterWeight = 0.80f;
constexpr float upwindLateralDiffractionWeight = 0.10f;
constexpr double shallowSurfDepthLowerMeters = 0.35;
constexpr double shallowSurfDepthUpperMeters = 3.5;
constexpr double deepWaterBreakingOnsetSlope = 0.18;
constexpr double shallowWaterBreakingSlopeReduction = 0.08;
constexpr double deepWaterFullFoamSlope = 0.42;
constexpr double shallowWaterFullFoamSlopeReduction = 0.14;

void computeDirectionalWaveExposureField(bool hasWaveDirection, double projectedEast, double projectedSouth,
                                         const std::vector<std::uint8_t>& connectedToOpenOcean,
                                         surfaceExplorer::LocalSurfaceFlowSnapshot& snapshotInOut) {
    const std::uint32_t side = snapshotInOut.gridSideCells;
    const std::size_t cellCount = static_cast<std::size_t>(side) * static_cast<std::size_t>(side);
    auto& exposure = snapshotInOut.waveExposureFraction;
    exposure.assign(cellCount, 0.0f);
    if (!hasWaveDirection) {
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            exposure[cellIndex] = connectedToOpenOcean[cellIndex] != 0U ? 1.0f : 0.0f;
        }
        return;
    }

    const std::int32_t sideSigned = static_cast<std::int32_t>(side);
    const auto inBounds = [&](std::int32_t cellRow, std::int32_t cellColumn) noexcept -> bool {
        return cellRow >= 0 && cellRow < sideSigned && cellColumn >= 0 && cellColumn < sideSigned;
    };
    const auto cellIsConnected = [&](std::int32_t cellRow, std::int32_t cellColumn) noexcept -> bool {
        return !inBounds(cellRow, cellColumn) ||
               connectedToOpenOcean[static_cast<std::size_t>(cellRow) * side + static_cast<std::size_t>(cellColumn)] !=
                   0U;
    };
    const auto sampleCompletedSliceTap =
        [&](std::int32_t currentRow, std::int32_t currentColumn, std::int32_t upwindRow, std::int32_t upwindColumn,
            std::int32_t lateralDeltaRow, std::int32_t lateralDeltaColumn) noexcept -> float {
        if (!inBounds(upwindRow, upwindColumn)) {
            return 1.0f;
        }
        const std::size_t upwindIndex =
            static_cast<std::size_t>(upwindRow) * side + static_cast<std::size_t>(upwindColumn);
        const float centerValue = connectedToOpenOcean[upwindIndex] != 0U ? exposure[upwindIndex] : 0.0f;
        const auto readLateral = [&](std::int32_t deltaSign) noexcept -> float {
            const std::int32_t lateralUpwindRow = upwindRow + deltaSign * lateralDeltaRow;
            const std::int32_t lateralUpwindColumn = upwindColumn + deltaSign * lateralDeltaColumn;
            const std::int32_t lateralCurrentRow = currentRow + deltaSign * lateralDeltaRow;
            const std::int32_t lateralCurrentColumn = currentColumn + deltaSign * lateralDeltaColumn;
            if (!inBounds(lateralUpwindRow, lateralUpwindColumn) ||
                !inBounds(lateralCurrentRow, lateralCurrentColumn)) {
                return centerValue;
            }
            const std::size_t lateralUpwindIndex =
                static_cast<std::size_t>(lateralUpwindRow) * side + static_cast<std::size_t>(lateralUpwindColumn);
            const std::size_t lateralCurrentIndex =
                static_cast<std::size_t>(lateralCurrentRow) * side + static_cast<std::size_t>(lateralCurrentColumn);
            return (connectedToOpenOcean[lateralUpwindIndex] != 0U && connectedToOpenOcean[lateralCurrentIndex] != 0U)
                       ? exposure[lateralUpwindIndex]
                       : centerValue;
        };
        return upwindCenterWeight * centerValue + upwindLateralDiffractionWeight * (readLateral(-1) + readLateral(+1));
    };

    const double absoluteEast = std::abs(projectedEast);
    const double absoluteSouth = std::abs(projectedSouth);
    const bool marchAlongColumns = absoluteEast >= absoluteSouth;
    const std::int32_t primaryStep =
        marchAlongColumns ? (projectedEast >= 0.0 ? 1 : -1) : (projectedSouth >= 0.0 ? 1 : -1);
    const std::int32_t secondaryStep =
        marchAlongColumns ? (projectedSouth >= 0.0 ? 1 : -1) : (projectedEast >= 0.0 ? 1 : -1);
    const float crossFraction = static_cast<float>((marchAlongColumns ? absoluteSouth : absoluteEast) /
                                                   std::max(marchAlongColumns ? absoluteEast : absoluteSouth, 1.0e-12));
    const std::int32_t primaryBegin = primaryStep > 0 ? 0 : (sideSigned - 1);
    const std::int32_t primaryEnd = primaryStep > 0 ? sideSigned : -1;
    const std::int32_t lateralDeltaRow = marchAlongColumns ? 1 : 0;
    const std::int32_t lateralDeltaColumn = marchAlongColumns ? 0 : 1;

    for (std::int32_t primaryCoordinate = primaryBegin; primaryCoordinate != primaryEnd;
         primaryCoordinate += primaryStep) {
        const std::int32_t upwindPrimary = primaryCoordinate - primaryStep;
        for (std::int32_t secondaryCoordinate = 0; secondaryCoordinate < sideSigned; ++secondaryCoordinate) {
            const std::int32_t row = marchAlongColumns ? secondaryCoordinate : primaryCoordinate;
            const std::int32_t column = marchAlongColumns ? primaryCoordinate : secondaryCoordinate;
            const std::size_t cellIndex = static_cast<std::size_t>(row) * side + static_cast<std::size_t>(column);
            if (connectedToOpenOcean[cellIndex] == 0U) {
                continue;
            }
            const std::int32_t upwindRow = marchAlongColumns ? secondaryCoordinate : upwindPrimary;
            const std::int32_t upwindColumn = marchAlongColumns ? upwindPrimary : secondaryCoordinate;
            const float primarySample =
                sampleCompletedSliceTap(row, column, upwindRow, upwindColumn, lateralDeltaRow, lateralDeltaColumn);
            if (!(crossFraction > 1.0e-6f)) {
                exposure[cellIndex] = std::clamp(primarySample, 0.0f, 1.0f);
                continue;
            }
            const std::int32_t shiftedSecondary = secondaryCoordinate - secondaryStep;
            const std::int32_t shiftedUpwindRow = marchAlongColumns ? shiftedSecondary : upwindPrimary;
            const std::int32_t shiftedUpwindColumn = marchAlongColumns ? upwindPrimary : shiftedSecondary;
            const std::int32_t adjacentShiftedRow = marchAlongColumns ? shiftedSecondary : primaryCoordinate;
            const std::int32_t adjacentShiftedColumn = marchAlongColumns ? primaryCoordinate : shiftedSecondary;
            const bool diagonalBridgeOpen =
                cellIsConnected(upwindRow, upwindColumn) || cellIsConnected(adjacentShiftedRow, adjacentShiftedColumn);
            const float shiftedSample =
                diagonalBridgeOpen ? sampleCompletedSliceTap(row, column, shiftedUpwindRow, shiftedUpwindColumn,
                                                             lateralDeltaRow, lateralDeltaColumn)
                                   : 0.0f;
            exposure[cellIndex] =
                std::clamp((1.0f - crossFraction) * primarySample + crossFraction * shiftedSample, 0.0f, 1.0f);
        }
    }
}

void computeShallowWaterBreakingFoamField(surfaceExplorer::LocalSurfaceFlowSnapshot& snapshotInOut) {
    const std::uint32_t side = snapshotInOut.gridSideCells;
    const std::size_t cellCount = static_cast<std::size_t>(side) * static_cast<std::size_t>(side);
    const double inverseSpacing = 1.0 / std::max(snapshotInOut.cellSpacingMeters, 1.0e-3);
    auto& breakingFoam = snapshotInOut.breakingFoamFraction;
    breakingFoam.assign(cellCount, 0.0f);

    const auto wetNeighborSlope = [&](double centerElevation, std::size_t neighborIndex) noexcept -> double {
        return snapshotInOut.mobileDepthMeters[neighborIndex] > detail::wetConnectivityMinimumDepthMeters
                   ? (std::abs(snapshotInOut.surfaceElevationMeters[neighborIndex] - centerElevation) * inverseSpacing)
                   : 0.0;
    };
    for (std::uint32_t row = 0U; row < side; ++row) {
        for (std::uint32_t column = 0U; column < side; ++column) {
            const std::size_t cellIndex = static_cast<std::size_t>(row) * side + column;
            const float depthMeters = snapshotInOut.mobileDepthMeters[cellIndex];
            if (!(depthMeters > detail::wetConnectivityMinimumDepthMeters)) {
                continue;
            }
            const double centerElevation = snapshotInOut.surfaceElevationMeters[cellIndex];
            const double maximumEastSlope =
                std::max(column > 0U ? wetNeighborSlope(centerElevation, cellIndex - 1U) : 0.0,
                         column + 1U < side ? wetNeighborSlope(centerElevation, cellIndex + 1U) : 0.0);
            const double maximumSouthSlope =
                std::max(row > 0U ? wetNeighborSlope(centerElevation, cellIndex - side) : 0.0,
                         row + 1U < side ? wetNeighborSlope(centerElevation, cellIndex + side) : 0.0);
            const double slopeMagnitude = std::hypot(maximumEastSlope, maximumSouthSlope);
            const double shallowFactor =
                1.0 - simulation::math::evaluateSmoothStep(shallowSurfDepthLowerMeters, shallowSurfDepthUpperMeters,
                                                           static_cast<double>(depthMeters));
            const double onsetSlope = deepWaterBreakingOnsetSlope - shallowWaterBreakingSlopeReduction * shallowFactor;
            const double fullFoamSlope = deepWaterFullFoamSlope - shallowWaterFullFoamSlopeReduction * shallowFactor;
            breakingFoam[cellIndex] =
                static_cast<float>(simulation::math::evaluateSmoothStep(onsetSlope, fullFoamSlope, slopeMagnitude));
        }
    }
}

} // namespace

void computeSnapshotWaveExposureAndFoam(const PatchOceanWaveForcingState& oceanWaveForcing,
                                        surfaceExplorer::LocalSurfaceFlowSnapshot& snapshotInOut) {
    if (snapshotInOut.fluidKind != surfaceExplorer::SurfaceFlowFluidKind::Water || snapshotInOut.gridSideCells < 2U ||
        !(snapshotInOut.cellSpacingMeters > 0.0)) {
        return;
    }
    const std::uint32_t side = snapshotInOut.gridSideCells;
    const std::size_t cellCount = static_cast<std::size_t>(side) * static_cast<std::size_t>(side);
    if (snapshotInOut.mobileDepthMeters.size() != cellCount ||
        snapshotInOut.surfaceElevationMeters.size() != cellCount) {
        return;
    }

    bool hasWaveDirection = false;
    double projectedEast = 0.0;
    double projectedSouth = 0.0;
    detail::resolveProjectedWaveDirection(oceanWaveForcing, snapshotInOut, hasWaveDirection, projectedEast,
                                          projectedSouth);

    thread_local detail::CachedWaveExposureTopology cache{};
    if (detail::matchesCachedWaveExposureTopology(cache, snapshotInOut, cellCount, hasWaveDirection, projectedEast,
                                                  projectedSouth)) {
        snapshotInOut.waveExposureFraction.assign(cache.waveExposureFraction.begin(), cache.waveExposureFraction.end());
    } else {
        detail::populateWaveExposureWetMask(snapshotInOut.mobileDepthMeters, cellCount, cache.wetMask);
        detail::computeOpenOceanConnectivityMaskFromWetMask(side, cache.wetMask, cache.connectedMask,
                                                            cache.frontierQueue);
        computeDirectionalWaveExposureField(hasWaveDirection, projectedEast, projectedSouth, cache.connectedMask,
                                            snapshotInOut);
        cache.valid = std::isfinite(snapshotInOut.sessionElapsedSeconds);
        cache.gridSideCells = side;
        cache.cellSpacingMeters = snapshotInOut.cellSpacingMeters;
        cache.worldCrustSeed = snapshotInOut.worldCrustSeed;
        cache.centerDirectionUnit = snapshotInOut.centerDirectionUnit;
        cache.eastAxisUnit = snapshotInOut.eastAxisUnit;
        cache.southAxisUnit = snapshotInOut.southAxisUnit;
        cache.lastComputedSessionElapsedSeconds = cache.valid ? snapshotInOut.sessionElapsedSeconds : 0.0;
        cache.hasWaveDirection = hasWaveDirection;
        cache.projectedEast = projectedEast;
        cache.projectedSouth = projectedSouth;
        cache.waveExposureFraction.assign(snapshotInOut.waveExposureFraction.begin(),
                                          snapshotInOut.waveExposureFraction.end());
    }
    computeShallowWaterBreakingFoamField(snapshotInOut);
    snapshotInOut.carriesObstacleAwareWaves = true;
}

} // namespace derivean::engine::surfaceFlowPatch
