#include "column-climate/fn/ApplySparseVoronoiMultigridCycle.hpp"

#include "column-climate/fn/CoarsestVoronoiLinearSolver.hpp"
#include "column-climate/fn/SparseVoronoiMultigridSmoothers.hpp"
#include "column-climate/fn/SparseVoronoiSolverPrimitives.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::simulation::columnClimate {
namespace {

void runCoarseVoronoiCycle(std::size_t coarseLevelIndex, SparseVoronoiMultigridHierarchy& hierarchy,
                           core::WorkQueue* activeWorkQueue) {
    const auto& level = hierarchy.coarseLevels[coarseLevelIndex];
    const std::span<const double> rightHandSide = hierarchy.coarseRightHandSides[coarseLevelIndex];
    const std::span<double> solution = hierarchy.coarseSolutions[coarseLevelIndex];

    if (coarseLevelIndex == 0U) {
        if (hierarchy.coarsestFactorization.valid) {
            solveCoarsestVoronoiLevelPartialPivot(hierarchy.coarsestFactorization, rightHandSide, solution,
                                                  hierarchy.coarsestPermutedRightHandSide);
            for (std::uint32_t cellIndex = 0U; cellIndex < level.cellCount; ++cellIndex) {
                if (level.activeCellMask[cellIndex] == 0U) {
                    solution[cellIndex] = 0.0;
                }
            }
            return;
        }
        std::ranges::fill(solution, 0.0);
        for (int sweep = 0; sweep < 8; ++sweep) {
            detail::runCoarseGaussSeidelSweep(level, rightHandSide, solution, false);
        }
        for (int sweep = 0; sweep < 8; ++sweep) {
            detail::runCoarseGaussSeidelSweep(level, rightHandSide, solution, true);
        }
        return;
    }

    const bool useParallelCoarseSmoother = (level.cellCount >= detail::sparseVoronoiParallelDispatchMinimumCells);
    const std::size_t levelChunkSize = planetColumns::chooseDeterministicColumnChunkSize(level.cellCount);
    std::span<double> activeSolution = solution;
    if (useParallelCoarseSmoother) {
        if (hierarchy.coarseSmootherScratch.size() < level.cellCount) {
            hierarchy.coarseSmootherScratch.resize(level.cellCount, 0.0);
        }
        activeSolution = std::span<double>{hierarchy.coarseSmootherScratch.data(), level.cellCount};
        detail::runCoarseChunkGaussSeidelPreSmooth(level, rightHandSide, activeSolution, levelChunkSize,
                                                   activeWorkQueue);
    } else {
        std::ranges::fill(solution, 0.0);
        detail::runCoarseGaussSeidelSweep(level, rightHandSide, solution, false);
    }

    const std::size_t nextCoarseIndex = coarseLevelIndex - 1U;
    const auto& transfer = hierarchy.geometryHierarchy->transfersToCoarser[nextCoarseIndex];
    detail::computeCoarseResidualAndRestrict(
        level, rightHandSide, activeSolution, hierarchy.coarseResiduals[coarseLevelIndex], transfer,
        hierarchy.coarseLevels[nextCoarseIndex], hierarchy.coarseRightHandSides[nextCoarseIndex], activeWorkQueue);
    runCoarseVoronoiCycle(nextCoarseIndex, hierarchy, activeWorkQueue);

    const double overrelaxation = hierarchy.coarseCorrectionOverrelaxation;
    const double* coarseSolutionData = hierarchy.coarseSolutions[nextCoarseIndex].data();
    const auto* parentCells = transfer.parentCoarseCellByFineCell.data();
    const auto* activeMask = level.activeCellMask.data();
    double* activeSolutionData = activeSolution.data();
    planetColumns::dispatchDeterministicChunks(
        level.cellCount, levelChunkSize, useParallelCoarseSmoother ? activeWorkQueue : nullptr,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t fineCell = beginIndex; fineCell < endIndex; ++fineCell) {
                if (activeMask[fineCell] != 0U) {
                    activeSolutionData[fineCell] += overrelaxation * coarseSolutionData[parentCells[fineCell]];
                }
            }
        });
    if (useParallelCoarseSmoother) {
        detail::runCoarseChunkGaussSeidelPostSmooth(level, rightHandSide, activeSolution, solution, levelChunkSize,
                                                    activeWorkQueue);
    } else {
        detail::runCoarseGaussSeidelSweep(level, rightHandSide, solution, true);
    }
}

void ensureMultigridCycleScratch(const SparseVoronoiLinearSystem& finestSystem,
                                 SparseVoronoiMultigridHierarchy& hierarchy) {
    const std::size_t finestCellCount = finestSystem.cellCount;
    const std::size_t coarseCount = hierarchy.coarseLevels.size();
    if (hierarchy.finestSmootherScratch.size() != finestCellCount) {
        hierarchy.finestSmootherScratch.resize(finestCellCount, 0.0);
    }
    if (hierarchy.coarseRightHandSides.size() != coarseCount) {
        hierarchy.coarseRightHandSides.resize(coarseCount);
        hierarchy.coarseSolutions.resize(coarseCount);
        hierarchy.coarseResiduals.resize(coarseCount);
    }
    for (std::size_t levelIndex = 0U; levelIndex < coarseCount; ++levelIndex) {
        const std::size_t size = hierarchy.coarseLevels[levelIndex].cellCount;
        if (hierarchy.coarseRightHandSides[levelIndex].size() != size) {
            hierarchy.coarseRightHandSides[levelIndex].resize(size, 0.0);
            hierarchy.coarseSolutions[levelIndex].resize(size, 0.0);
            hierarchy.coarseResiduals[levelIndex].resize(size, 0.0);
        }
    }
    const std::size_t coarsestCellCount = hierarchy.coarseLevels.front().cellCount;
    if (hierarchy.coarsestPermutedRightHandSide.size() != coarsestCellCount) {
        hierarchy.coarsestPermutedRightHandSide.resize(coarsestCellCount, 0.0);
    }
}

} // namespace

void applySparseVoronoiMultigridCycle(const SparseVoronoiLinearSystem& finestSystem,
                                      SparseVoronoiMultigridHierarchy& hierarchy,
                                      std::span<const double> finestInverseDiagonal,
                                      std::span<const double> rightHandSide, std::span<double> solutionOut,
                                      std::size_t chunkSize, core::WorkQueue* activeWorkQueue, bool* allFiniteOut) {
    if (allFiniteOut != nullptr) {
        *allFiniteOut = true;
    }
    const std::size_t cellCount = finestSystem.cellCount;
    if (cellCount == 0U || !hierarchy.topologyReady || hierarchy.coarseLevels.empty()) {
        return;
    }
    ensureMultigridCycleScratch(finestSystem, hierarchy);

    const bool useParallelFinestSmoother = (cellCount >= detail::sparseVoronoiParallelDispatchMinimumCells);
    const std::uint8_t* neighborCounts = finestSystem.neighborCounts.data();
    const double* rightHandSideData = rightHandSide.data();
    std::span<double> activeSolution =
        useParallelFinestSmoother ? std::span<double>{hierarchy.finestSmootherScratch} : solutionOut;
    double* activeSolutionData = activeSolution.data();

    if (useParallelFinestSmoother) {
        detail::runFinestChunkGaussSeidelPreSmooth(finestSystem, finestInverseDiagonal, rightHandSide, activeSolution,
                                                   chunkSize, activeWorkQueue);
    } else {
        std::ranges::fill(solutionOut, 0.0);
        detail::runFinestSerialGaussSeidelSweep(finestSystem, finestInverseDiagonal, rightHandSide, solutionOut, false);
    }

    // Fuse finest residual evaluation directly into coarse P_0^T restriction (zero finestResidual buffer traffic!).
    const std::size_t topCoarseIndex = hierarchy.coarseLevels.size() - 1U;
    const auto& topTransfer = hierarchy.geometryHierarchy->transfersToCoarser[topCoarseIndex];
    const auto& topCoarse = hierarchy.coarseLevels[topCoarseIndex];
    const auto* topChildOffsets = topTransfer.fineChildrenOffsetsByCoarseCell.data();
    const auto* topFineChildren = topTransfer.fineChildrenByCoarseCell.data();
    const auto* topActiveMask = topCoarse.activeCellMask.data();
    double* topCoarseRightHandSide = hierarchy.coarseRightHandSides[topCoarseIndex].data();
    const std::size_t restrictionChunkSize = std::max<std::size_t>(128U, chunkSize / 4U);
    planetColumns::dispatchDeterministicChunks(
        topCoarse.cellCount, restrictionChunkSize, useParallelFinestSmoother ? activeWorkQueue : nullptr,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t coarseCell = beginIndex; coarseCell < endIndex; ++coarseCell) {
                if (topActiveMask[coarseCell] == 0U) {
                    topCoarseRightHandSide[coarseCell] = 0.0;
                    continue;
                }
                double sum = 0.0;
                const std::uint32_t childBegin = topChildOffsets[coarseCell];
                const std::uint32_t childEnd = topChildOffsets[coarseCell + 1U];
                for (std::uint32_t slot = childBegin; slot < childEnd; ++slot) {
                    const std::uint32_t fineCell = topFineChildren[slot];
                    if (neighborCounts[fineCell] > 0U) {
                        sum += rightHandSideData[fineCell] -
                               detail::evaluateSparseRowAction(finestSystem, fineCell, activeSolutionData);
                    }
                }
                topCoarseRightHandSide[coarseCell] = sum;
            }
        });

    runCoarseVoronoiCycle(topCoarseIndex, hierarchy, activeWorkQueue);

    const double overrelaxation = hierarchy.coarseCorrectionOverrelaxation;
    const double* topCoarseSolution = hierarchy.coarseSolutions[topCoarseIndex].data();
    const auto* topParentCells = topTransfer.parentCoarseCellByFineCell.data();
    core::WorkQueue* prolongationQueue = (cellCount >= 16384U) ? activeWorkQueue : nullptr;
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, prolongationQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            namespace highway = hwy::HWY_NAMESPACE;
            const highway::ScalableTag<double> doubleTag;
            const highway::Rebind<std::int64_t, highway::ScalableTag<double>> indexTag;
            const highway::Rebind<std::uint32_t, highway::ScalableTag<double>> parentIndexTag;
            const std::size_t laneCount = highway::Lanes(doubleTag);
            const auto overrelaxationVector = highway::Set(doubleTag, overrelaxation);
            std::size_t cellIndex = beginIndex;
            for (; cellIndex + laneCount <= endIndex; cellIndex += laneCount) {
                bool anyActive = false;
                bool allActive = true;
                for (std::size_t lane = 0U; lane < laneCount; ++lane) {
                    const bool active = neighborCounts[cellIndex + lane] > 0U;
                    anyActive |= active;
                    allActive &= active;
                }
                if (!anyActive) {
                    continue;
                }
                if (allActive) {
                    const auto parents =
                        highway::PromoteTo(indexTag, highway::LoadU(parentIndexTag, topParentCells + cellIndex));
                    const auto coarseValues = highway::GatherIndex(doubleTag, topCoarseSolution, parents);
                    const auto updated = highway::MulAdd(overrelaxationVector, coarseValues,
                                                         highway::LoadU(doubleTag, activeSolutionData + cellIndex));
                    highway::StoreU(updated, doubleTag, activeSolutionData + cellIndex);
                } else {
                    for (std::size_t lane = 0U; lane < laneCount; ++lane) {
                        const std::size_t index = cellIndex + lane;
                        if (neighborCounts[index] > 0U) {
                            activeSolutionData[index] += overrelaxation * topCoarseSolution[topParentCells[index]];
                        }
                    }
                }
            }
            for (; cellIndex < endIndex; ++cellIndex) {
                if (neighborCounts[cellIndex] > 0U) {
                    activeSolutionData[cellIndex] += overrelaxation * topCoarseSolution[topParentCells[cellIndex]];
                }
            }
        });

    bool allFinite = true;
    if (useParallelFinestSmoother) {
        allFinite =
            detail::runFinestChunkGaussSeidelPostSmooth(finestSystem, finestInverseDiagonal, rightHandSide,
                                                        activeSolution, solutionOut, chunkSize, activeWorkQueue);
    } else {
        allFinite = detail::runFinestSerialGaussSeidelSweep(finestSystem, finestInverseDiagonal, rightHandSide,
                                                            solutionOut, true);
    }
    if (allFiniteOut != nullptr) {
        *allFiniteOut = allFinite;
    }
}

} // namespace derivean::simulation::columnClimate
