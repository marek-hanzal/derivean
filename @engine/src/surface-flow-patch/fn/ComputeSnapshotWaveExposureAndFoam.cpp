#include "surface-flow-patch/fn/ComputeSnapshotWaveExposureAndFoam.hpp"

#include "math/fn/Smoothstep.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {
namespace {

constexpr float wetConnectivityMinimumDepthMeters = 0.05f;
constexpr float upwindCenterWeight = 0.80f;
constexpr float upwindLateralDiffractionWeight = 0.10f;
constexpr double shallowSurfDepthLowerMeters = 0.35;
constexpr double shallowSurfDepthUpperMeters = 3.5;
constexpr double deepWaterBreakingOnsetSlope = 0.18;
constexpr double shallowWaterBreakingSlopeReduction = 0.08;
constexpr double deepWaterFullFoamSlope = 0.42;
constexpr double shallowWaterFullFoamSlopeReduction = 0.14;

void computeOpenOceanConnectivityMask(const surfaceExplorer::LocalSurfaceFlowSnapshot& snapshot,
                                      std::vector<std::uint8_t>& connectedMaskOut) {
    const std::uint32_t side = snapshot.gridSideCells;
    const std::size_t cellCount = static_cast<std::size_t>(side) * static_cast<std::size_t>(side);
    connectedMaskOut.assign(cellCount, 0U);
    std::vector<std::uint32_t> frontierQueue;
    frontierQueue.reserve(cellCount);

    const auto enqueueIfWet = [&](std::uint32_t row, std::uint32_t column) noexcept {
        const std::size_t cellIndex = static_cast<std::size_t>(row) * side + column;
        if (connectedMaskOut[cellIndex] == 0U &&
            snapshot.mobileDepthMeters[cellIndex] > wetConnectivityMinimumDepthMeters) {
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

    std::size_t readCursor = 0U;
    while (readCursor < frontierQueue.size()) {
        const std::uint32_t currentIndex = frontierQueue[readCursor++];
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

void computeDirectionalWaveExposureField(const LocalSurfaceFlowPatch& referencePatch,
                                         const std::vector<std::uint8_t>& connectedToOpenOcean,
                                         surfaceExplorer::LocalSurfaceFlowSnapshot& snapshotInOut) {
    const std::uint32_t side = snapshotInOut.gridSideCells;
    const std::size_t cellCount = static_cast<std::size_t>(side) * static_cast<std::size_t>(side);
    auto& exposure = snapshotInOut.waveExposureFraction;
    exposure.assign(cellCount, 0.0f);

    double projectedEast = 0.0;
    double projectedSouth = 0.0;
    bool hasWaveDirection = false;
    if (referencePatch.oceanWaveForcing.valid) {
        projectedEast = glm::dot(referencePatch.oceanWaveForcing.dominantWaveDirectionUnit, snapshotInOut.eastAxisUnit);
        projectedSouth =
            glm::dot(referencePatch.oceanWaveForcing.dominantWaveDirectionUnit, snapshotInOut.southAxisUnit);
        const double tangentLength = std::hypot(projectedEast, projectedSouth);
        if (std::isfinite(tangentLength) && tangentLength > 1.0e-9) {
            projectedEast /= tangentLength;
            projectedSouth /= tangentLength;
            hasWaveDirection = true;
        }
    }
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

    // Semi-Lagrangian slice-by-slice upwind sweep along the dominant propagation axis so every read on the previous
    // slice is already finalized (exact 1.0 on open ocean, exact 0.0 in enclosed pools and direct rock shadows, and
    // smooth Sommerfeld lateral diffraction around headland tips at arbitrary wave angles).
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
    const std::int32_t columnStep = projectedEast >= 0.0 ? 1 : -1;
    const std::int32_t rowStep = projectedSouth >= 0.0 ? 1 : -1;
    const std::int32_t primaryStep = marchAlongColumns ? columnStep : rowStep;
    const std::int32_t secondaryStep = marchAlongColumns ? rowStep : columnStep;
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
        return snapshotInOut.mobileDepthMeters[neighborIndex] > wetConnectivityMinimumDepthMeters
                   ? (std::abs(snapshotInOut.surfaceElevationMeters[neighborIndex] - centerElevation) * inverseSpacing)
                   : 0.0;
    };

    for (std::uint32_t row = 0U; row < side; ++row) {
        for (std::uint32_t column = 0U; column < side; ++column) {
            const std::size_t cellIndex = static_cast<std::size_t>(row) * side + column;
            const float depthMeters = snapshotInOut.mobileDepthMeters[cellIndex];
            if (!(depthMeters > wetConnectivityMinimumDepthMeters)) {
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

void computeSnapshotWaveExposureAndFoam(const LocalSurfaceFlowPatch& referencePatch,
                                        surfaceExplorer::LocalSurfaceFlowSnapshot& snapshotInOut) {
    if (snapshotInOut.fluidKind != surfaceExplorer::SurfaceFlowFluidKind::Water || snapshotInOut.gridSideCells < 2U ||
        !(snapshotInOut.cellSpacingMeters > 0.0)) {
        return;
    }
    const std::size_t expectedCells =
        static_cast<std::size_t>(snapshotInOut.gridSideCells) * static_cast<std::size_t>(snapshotInOut.gridSideCells);
    if (snapshotInOut.mobileDepthMeters.size() != expectedCells ||
        snapshotInOut.surfaceElevationMeters.size() != expectedCells) {
        return;
    }
    std::vector<std::uint8_t> connectedToOpenOcean;
    computeOpenOceanConnectivityMask(snapshotInOut, connectedToOpenOcean);
    computeDirectionalWaveExposureField(referencePatch, connectedToOpenOcean, snapshotInOut);
    computeShallowWaterBreakingFoamField(snapshotInOut);
    snapshotInOut.carriesObstacleAwareWaves = true;
}

} // namespace derivean::engine::surfaceFlowPatch
