// Cohesive sparse Voronoi multigrid smoothers and restriction kernels (311 lines): serial and deterministic chunk-local
// forward/backward Gauss-Seidel smoothers plus parallel coarse residual restriction for 1T == NT bitwise parity.
#pragma once

#include "column-climate/fn/SparseVoronoiSolverPrimitives.hpp"
#include "column-climate/schema/SparseVoronoiLinearSystem.hpp"
#include "column-climate/schema/SparseVoronoiMultigridHierarchy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::simulation::columnClimate::detail {

inline bool runFinestSerialGaussSeidelSweep(const SparseVoronoiLinearSystem& system,
                                            std::span<const double> inverseDiagonal,
                                            std::span<const double> rightHandSide, std::span<double> solution,
                                            bool reverseOrder) noexcept {
    const std::size_t cellCount = system.rows.size();
    const auto* rows = system.rows.data();
    const double* inverseDiagonalData = inverseDiagonal.data();
    const double* rightHandSideData = rightHandSide.data();
    double* solutionData = solution.data();
    bool allFinite = true;

    const auto relaxRow = [&](std::size_t cellIndex) noexcept {
        const auto& row = rows[cellIndex];
        double updatedValue = 0.0;
        if (row.neighborCount == 0U) {
            updatedValue = inverseDiagonalData[cellIndex] * rightHandSideData[cellIndex];
        } else {
            double offDiagonalSum = 0.0;
            for (std::uint8_t slot = 0U; slot < row.neighborCount; ++slot) {
                offDiagonalSum += row.offDiagonalWeights[slot] * solutionData[row.neighborCellIndices[slot]];
            }
            updatedValue = inverseDiagonalData[cellIndex] * (rightHandSideData[cellIndex] - offDiagonalSum);
        }
        solutionData[cellIndex] = updatedValue;
        allFinite = allFinite && std::isfinite(updatedValue);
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
    return allFinite;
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
// already-updated targetSolution for intra-chunk neighbors (zero data race, exact 1T == NT bitwise parity), fused
// with finite-value verification to eliminate a separate WorkQueue barrier per BiCGSTAB preconditioner call.
[[nodiscard]] inline bool runFinestChunkGaussSeidelPostSmooth(const SparseVoronoiLinearSystem& system,
                                                              std::span<const double> inverseDiagonal,
                                                              std::span<const double> rightHandSide,
                                                              std::span<const double> sourceSolution,
                                                              std::span<double> targetSolutionOut,
                                                              std::size_t chunkSize, core::WorkQueue* activeWorkQueue) {
    const std::size_t cellCount = system.rows.size();
    const auto* rows = system.rows.data();
    const double* inverseDiagonalData = inverseDiagonal.data();
    const double* rightHandSideData = rightHandSide.data();
    const double* sourceData = sourceSolution.data();
    double* targetData = targetSolutionOut.data();
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<std::uint8_t> chunkFiniteBuffer(chunkCount, 1U);
    std::uint8_t* chunkFinite = chunkFiniteBuffer.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, activeWorkQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            bool localFinite = true;
            for (std::size_t cellIndex = endIndex; cellIndex-- > beginIndex;) {
                const auto& row = rows[cellIndex];
                double updatedValue = 0.0;
                if (row.neighborCount == 0U) {
                    updatedValue = inverseDiagonalData[cellIndex] * rightHandSideData[cellIndex];
                } else {
                    double offDiagonalSum = 0.0;
                    for (std::uint8_t slot = 0U; slot < row.neighborCount; ++slot) {
                        const std::uint32_t neighborIndex = row.neighborCellIndices[slot];
                        const double neighborValue = (neighborIndex > cellIndex && neighborIndex < endIndex)
                                                         ? targetData[neighborIndex]
                                                         : sourceData[neighborIndex];
                        offDiagonalSum += row.offDiagonalWeights[slot] * neighborValue;
                    }
                    updatedValue = inverseDiagonalData[cellIndex] * (rightHandSideData[cellIndex] - offDiagonalSum);
                }
                targetData[cellIndex] = updatedValue;
                localFinite = localFinite && std::isfinite(updatedValue);
            }
            chunkFinite[chunkIndex] = localFinite ? 1U : 0U;
        });

    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        if (chunkFinite[chunkIndex] == 0U) {
            return false;
        }
    }
    return true;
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

inline void runCoarseChunkGaussSeidelPreSmooth(const SparseVoronoiCoarseMatrixLevel& level,
                                               std::span<const double> rightHandSide, std::span<double> solutionOut,
                                               std::size_t chunkSize, core::WorkQueue* activeWorkQueue) {
    const std::uint32_t cellCount = level.cellCount;
    const auto* activeMask = level.activeCellMask.data();
    const auto* rowOffsets = level.rowOffsets.data();
    const auto* neighbors = level.neighborCellIndices.data();
    const auto* offDiagonals = level.offDiagonalWeights.data();
    const double* inverseDiagonals = level.inverseDiagonalWeights.data();
    const double* rightHandSideData = rightHandSide.data();
    double* solutionData = solutionOut.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, activeWorkQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const std::uint32_t cellIndex = static_cast<std::uint32_t>(index);
                if (activeMask[cellIndex] == 0U) {
                    solutionData[cellIndex] = 0.0;
                    continue;
                }
                double offDiagonalSum = 0.0;
                const std::uint32_t rowBegin = rowOffsets[cellIndex];
                const std::uint32_t rowEnd = rowOffsets[cellIndex + 1U];
                for (std::uint32_t entry = rowBegin; entry < rowEnd; ++entry) {
                    const std::uint32_t neighborIndex = neighbors[entry];
                    if (neighborIndex >= beginIndex && neighborIndex < cellIndex) {
                        offDiagonalSum += offDiagonals[entry] * solutionData[neighborIndex];
                    }
                }
                solutionData[cellIndex] = inverseDiagonals[cellIndex] * (rightHandSideData[cellIndex] - offDiagonalSum);
            }
        });
}

inline void runCoarseChunkGaussSeidelPostSmooth(const SparseVoronoiCoarseMatrixLevel& level,
                                                std::span<const double> rightHandSide,
                                                std::span<const double> sourceSolution,
                                                std::span<double> targetSolutionOut, std::size_t chunkSize,
                                                core::WorkQueue* activeWorkQueue) {
    const std::uint32_t cellCount = level.cellCount;
    const auto* activeMask = level.activeCellMask.data();
    const auto* rowOffsets = level.rowOffsets.data();
    const auto* neighbors = level.neighborCellIndices.data();
    const auto* offDiagonals = level.offDiagonalWeights.data();
    const double* inverseDiagonals = level.inverseDiagonalWeights.data();
    const double* rightHandSideData = rightHandSide.data();
    const double* sourceData = sourceSolution.data();
    double* targetData = targetSolutionOut.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, activeWorkQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = endIndex; index-- > beginIndex;) {
                const std::uint32_t cellIndex = static_cast<std::uint32_t>(index);
                if (activeMask[cellIndex] == 0U) {
                    targetData[cellIndex] = 0.0;
                    continue;
                }
                double offDiagonalSum = 0.0;
                const std::uint32_t rowBegin = rowOffsets[cellIndex];
                const std::uint32_t rowEnd = rowOffsets[cellIndex + 1U];
                for (std::uint32_t entry = rowBegin; entry < rowEnd; ++entry) {
                    const std::uint32_t neighborIndex = neighbors[entry];
                    const double neighborValue = (neighborIndex > cellIndex && neighborIndex < endIndex)
                                                     ? targetData[neighborIndex]
                                                     : sourceData[neighborIndex];
                    offDiagonalSum += offDiagonals[entry] * neighborValue;
                }
                targetData[cellIndex] = inverseDiagonals[cellIndex] * (rightHandSideData[cellIndex] - offDiagonalSum);
            }
        });
}

inline void computeCoarseResidualAndRestrict(
    const SparseVoronoiCoarseMatrixLevel& fineLevel, std::span<const double> fineRightHandSide,
    std::span<const double> fineSolution, std::span<double> fineResidualScratch,
    const sphericalMultigrid::SphericalHierarchyTransfer& transfer, const SparseVoronoiCoarseMatrixLevel& coarseLevel,
    std::span<double> coarseRightHandSide, core::WorkQueue* activeWorkQueue = nullptr) {
    const std::uint32_t fineCount = fineLevel.cellCount;
    const auto* fineActive = fineLevel.activeCellMask.data();
    const auto* diagonals = fineLevel.diagonalWeights.data();
    const auto* rowOffsets = fineLevel.rowOffsets.data();
    const auto* neighbors = fineLevel.neighborCellIndices.data();
    const auto* offDiagonals = fineLevel.offDiagonalWeights.data();
    const double* fineRightHandSideData = fineRightHandSide.data();
    const double* fineSolutionData = fineSolution.data();
    double* fineResidualData = fineResidualScratch.data();

    const std::size_t fineChunkSize = planetColumns::chooseDeterministicColumnChunkSize(fineCount);
    core::WorkQueue* levelQueue = (fineCount >= sparseVoronoiParallelDispatchMinimumCells) ? activeWorkQueue : nullptr;
    planetColumns::dispatchDeterministicChunks(
        fineCount, fineChunkSize, levelQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const std::uint32_t cellIndex = static_cast<std::uint32_t>(index);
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
        });

    const auto* childOffsets = transfer.fineChildrenOffsetsByCoarseCell.data();
    const auto* fineChildren = transfer.fineChildrenByCoarseCell.data();
    const auto* coarseActive = coarseLevel.activeCellMask.data();
    double* coarseRightHandSideData = coarseRightHandSide.data();
    const std::size_t coarseChunkSize = planetColumns::chooseDeterministicColumnChunkSize(coarseLevel.cellCount);
    planetColumns::dispatchDeterministicChunks(coarseLevel.cellCount, coarseChunkSize, levelQueue,
                                               [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                                                   for (std::size_t index = beginIndex; index < endIndex; ++index) {
                                                       const std::uint32_t coarseCell =
                                                           static_cast<std::uint32_t>(index);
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
                                               });
}

} // namespace derivean::simulation::columnClimate::detail
