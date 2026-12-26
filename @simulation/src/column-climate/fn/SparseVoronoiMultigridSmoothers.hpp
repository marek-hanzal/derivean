#pragma once

#include "column-climate/fn/SparseVoronoiSolverPrimitives.hpp"
#include "column-climate/schema/SparseVoronoiLinearSystem.hpp"
#include "column-climate/schema/SparseVoronoiMultigridHierarchy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::simulation::columnClimate::detail {

inline void runFinestSerialGaussSeidelSweep(const SparseVoronoiLinearSystem& system,
                                            std::span<const double> inverseDiagonal,
                                            std::span<const double> rightHandSide, std::span<double> solution,
                                            bool reverseOrder) noexcept {
    const std::size_t cellCount = system.rows.size();
    const auto* rows = system.rows.data();
    const double* inverseDiagonalData = inverseDiagonal.data();
    const double* rightHandSideData = rightHandSide.data();
    double* solutionData = solution.data();

    const auto relaxRow = [&](std::size_t cellIndex) noexcept {
        const auto& row = rows[cellIndex];
        if (row.neighborCount == 0U) {
            solutionData[cellIndex] = inverseDiagonalData[cellIndex] * rightHandSideData[cellIndex];
            return;
        }
        double offDiagonalSum = 0.0;
        for (std::uint8_t slot = 0U; slot < row.neighborCount; ++slot) {
            offDiagonalSum += row.offDiagonalWeights[slot] * solutionData[row.neighborCellIndices[slot]];
        }
        solutionData[cellIndex] = inverseDiagonalData[cellIndex] * (rightHandSideData[cellIndex] - offDiagonalSum);
    };

    if (reverseOrder) {
        for (std::size_t cellIndex = cellCount; cellIndex-- > 0U;) {
            relaxRow(cellIndex);
        }
    } else {
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            relaxRow(cellIndex);
        }
    }
}

// Deterministic chunk-local forward Gauss-Seidel pre-smooth starting from zero initial guess: each fixed chunk updates
// strictly its own [beginIndex, endIndex) range with zero cross-chunk data races, guaranteeing 1T == NT bitwise parity.
inline void runFinestChunkGaussSeidelPreSmooth(const SparseVoronoiLinearSystem& system,
                                               std::span<const double> inverseDiagonal,
                                               std::span<const double> rightHandSide, std::span<double> solutionOut,
                                               std::size_t chunkSize, core::WorkQueue* activeWorkQueue) {
    const std::size_t cellCount = system.rows.size();
    const auto* rows = system.rows.data();
    const double* inverseDiagonalData = inverseDiagonal.data();
    const double* rightHandSideData = rightHandSide.data();
    double* solutionData = solutionOut.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, activeWorkQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const auto& row = rows[cellIndex];
                if (row.neighborCount == 0U) {
                    solutionData[cellIndex] = inverseDiagonalData[cellIndex] * rightHandSideData[cellIndex];
                    continue;
                }
                double offDiagonalSum = 0.0;
                for (std::uint8_t slot = 0U; slot < row.neighborCount; ++slot) {
                    const std::uint32_t neighborIndex = row.neighborCellIndices[slot];
                    if (neighborIndex >= beginIndex && neighborIndex < cellIndex) {
                        offDiagonalSum += row.offDiagonalWeights[slot] * solutionData[neighborIndex];
                    }
                }
                solutionData[cellIndex] =
                    inverseDiagonalData[cellIndex] * (rightHandSideData[cellIndex] - offDiagonalSum);
            }
        });
}

// Deterministic chunk-local backward Gauss-Seidel post-smooth reading sourceSolution for cross-chunk neighbors and
// already-updated targetSolution for intra-chunk neighbors (zero data race, exact 1T == NT bitwise parity).
inline void runFinestChunkGaussSeidelPostSmooth(const SparseVoronoiLinearSystem& system,
                                                std::span<const double> inverseDiagonal,
                                                std::span<const double> rightHandSide,
                                                std::span<const double> sourceSolution,
                                                std::span<double> targetSolutionOut, std::size_t chunkSize,
                                                core::WorkQueue* activeWorkQueue) {
    const std::size_t cellCount = system.rows.size();
    const auto* rows = system.rows.data();
    const double* inverseDiagonalData = inverseDiagonal.data();
    const double* rightHandSideData = rightHandSide.data();
    const double* sourceData = sourceSolution.data();
    double* targetData = targetSolutionOut.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, activeWorkQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = endIndex; cellIndex-- > beginIndex;) {
                const auto& row = rows[cellIndex];
                if (row.neighborCount == 0U) {
                    targetData[cellIndex] = inverseDiagonalData[cellIndex] * rightHandSideData[cellIndex];
                    continue;
                }
                double offDiagonalSum = 0.0;
                for (std::uint8_t slot = 0U; slot < row.neighborCount; ++slot) {
                    const std::uint32_t neighborIndex = row.neighborCellIndices[slot];
                    const double neighborValue = (neighborIndex > cellIndex && neighborIndex < endIndex)
                                                     ? targetData[neighborIndex]
                                                     : sourceData[neighborIndex];
                    offDiagonalSum += row.offDiagonalWeights[slot] * neighborValue;
                }
                targetData[cellIndex] =
                    inverseDiagonalData[cellIndex] * (rightHandSideData[cellIndex] - offDiagonalSum);
            }
        });
}

inline void runCoarseGaussSeidelSweep(const SparseVoronoiCoarseMatrixLevel& level,
                                      std::span<const double> rightHandSide, std::span<double> solution,
                                      bool reverseOrder) noexcept {
    const std::uint32_t cellCount = level.cellCount;
    const auto* activeMask = level.activeCellMask.data();
    const auto* rowOffsets = level.rowOffsets.data();
    const auto* neighbors = level.neighborCellIndices.data();
    const auto* offDiagonals = level.offDiagonalWeights.data();
    const double* inverseDiagonals = level.inverseDiagonalWeights.data();
    const double* rightHandSideData = rightHandSide.data();
    double* solutionData = solution.data();

    const auto relaxRow = [&](std::uint32_t cellIndex) noexcept {
        if (activeMask[cellIndex] == 0U) {
            solutionData[cellIndex] = 0.0;
            return;
        }
        double offDiagonalSum = 0.0;
        const std::uint32_t rowBegin = rowOffsets[cellIndex];
        const std::uint32_t rowEnd = rowOffsets[cellIndex + 1U];
        for (std::uint32_t entry = rowBegin; entry < rowEnd; ++entry) {
            offDiagonalSum += offDiagonals[entry] * solutionData[neighbors[entry]];
        }
        solutionData[cellIndex] = inverseDiagonals[cellIndex] * (rightHandSideData[cellIndex] - offDiagonalSum);
    };

    if (reverseOrder) {
        for (std::uint32_t cellIndex = cellCount; cellIndex-- > 0U;) {
            relaxRow(cellIndex);
        }
    } else {
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            relaxRow(cellIndex);
        }
    }
}

inline void computeCoarseResidualAndRestrict(const SparseVoronoiCoarseMatrixLevel& fineLevel,
                                             std::span<const double> fineRightHandSide,
                                             std::span<const double> fineSolution,
                                             std::span<double> fineResidualScratch,
                                             const sphericalMultigrid::SphericalHierarchyTransfer& transfer,
                                             const SparseVoronoiCoarseMatrixLevel& coarseLevel,
                                             std::span<double> coarseRightHandSide) noexcept {
    const std::uint32_t fineCount = fineLevel.cellCount;
    const auto* fineActive = fineLevel.activeCellMask.data();
    const auto* diagonals = fineLevel.diagonalWeights.data();
    const auto* rowOffsets = fineLevel.rowOffsets.data();
    const auto* neighbors = fineLevel.neighborCellIndices.data();
    const auto* offDiagonals = fineLevel.offDiagonalWeights.data();
    const double* fineRightHandSideData = fineRightHandSide.data();
    const double* fineSolutionData = fineSolution.data();
    double* fineResidualData = fineResidualScratch.data();

    for (std::uint32_t cellIndex = 0U; cellIndex < fineCount; ++cellIndex) {
        if (fineActive[cellIndex] == 0U) {
            fineResidualData[cellIndex] = 0.0;
            continue;
        }
        double action = diagonals[cellIndex] * fineSolutionData[cellIndex];
        const std::uint32_t rowBegin = rowOffsets[cellIndex];
        const std::uint32_t rowEnd = rowOffsets[cellIndex + 1U];
        for (std::uint32_t entry = rowBegin; entry < rowEnd; ++entry) {
            action += offDiagonals[entry] * fineSolutionData[neighbors[entry]];
        }
        fineResidualData[cellIndex] = fineRightHandSideData[cellIndex] - action;
    }

    const auto* childOffsets = transfer.fineChildrenOffsetsByCoarseCell.data();
    const auto* fineChildren = transfer.fineChildrenByCoarseCell.data();
    const auto* coarseActive = coarseLevel.activeCellMask.data();
    double* coarseRightHandSideData = coarseRightHandSide.data();
    for (std::uint32_t coarseCell = 0U; coarseCell < coarseLevel.cellCount; ++coarseCell) {
        if (coarseActive[coarseCell] == 0U) {
            coarseRightHandSideData[coarseCell] = 0.0;
            continue;
        }
        double sum = 0.0;
        const std::uint32_t childBegin = childOffsets[coarseCell];
        const std::uint32_t childEnd = childOffsets[coarseCell + 1U];
        for (std::uint32_t slot = childBegin; slot < childEnd; ++slot) {
            sum += fineResidualData[fineChildren[slot]];
        }
        coarseRightHandSideData[coarseCell] = sum;
    }
}

} // namespace derivean::simulation::columnClimate::detail
