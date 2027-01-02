// Cohesive active-cell-aware non-symmetric spherical Voronoi Galerkin multigrid builder (423 lines): parallel
// deterministic CSR coarsening (1T == NT bitwise identical), diagonal-only Newton refreshes, and L1 LU factorization.
#include "column-climate/fn/BuildSparseVoronoiMultigrid.hpp"

#include "column-climate/fn/ApplySparseVoronoiMultigridCycle.hpp"
#include "column-climate/fn/CoarsestVoronoiLinearSolver.hpp"
#include "column-climate/fn/RescaleSparseVoronoiCoarseDiffusion.hpp"
#include "column-climate/fn/SparseVoronoiSolverPrimitives.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "scratch-memory/service/ThreadLocalScratchRegistry.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnClimate {
namespace {

struct CoarseOffDiagonalEntry {
    std::uint32_t neighborCellIndex = 0U;
    double weight = 0.0;
};

constexpr std::size_t parallelCoarsenRowSlotCapacity = 24U;
constexpr std::uint32_t parallelCoarsenMinimumCells = 2048U;

void accumulateOffDiagonalEntry(std::vector<CoarseOffDiagonalEntry>& entries, std::uint32_t neighborCellIndex,
                                double weight) {
    for (auto& existing : entries) {
        if (existing.neighborCellIndex == neighborCellIndex) {
            existing.weight += weight;
            return;
        }
    }
    entries.push_back(CoarseOffDiagonalEntry{.neighborCellIndex = neighborCellIndex, .weight = weight});
}

void finalizeCoarseRow(SparseVoronoiCoarseMatrixLevel& coarseLevel, std::uint32_t coarseCellIndex,
                       std::uint32_t activeChildCount, double diagonalSum, double baseTransportDiagonalSum,
                       std::vector<CoarseOffDiagonalEntry>& rowEntries) {
    coarseLevel.rowOffsets[coarseCellIndex] = static_cast<std::uint32_t>(coarseLevel.neighborCellIndices.size());
    if (activeChildCount == 0U) {
        coarseLevel.activeCellMask[coarseCellIndex] = 0U;
        coarseLevel.diagonalWeights[coarseCellIndex] = 1.0;
        coarseLevel.baseTransportDiagonalWeights[coarseCellIndex] = 1.0;
        coarseLevel.inverseDiagonalWeights[coarseCellIndex] = 1.0;
        return;
    }
    std::ranges::sort(rowEntries, {}, &CoarseOffDiagonalEntry::neighborCellIndex);
    for (const auto& entry : rowEntries) {
        if (entry.weight != 0.0) {
            coarseLevel.neighborCellIndices.push_back(entry.neighborCellIndex);
            coarseLevel.offDiagonalWeights.push_back(entry.weight);
        }
    }
    coarseLevel.activeCellMask[coarseCellIndex] = 1U;
    coarseLevel.diagonalWeights[coarseCellIndex] = diagonalSum;
    coarseLevel.baseTransportDiagonalWeights[coarseCellIndex] = baseTransportDiagonalSum;
    coarseLevel.inverseDiagonalWeights[coarseCellIndex] = detail::computeSafeInverseDiagonal(diagonalSum);
}

struct ParallelCoarsenScratch {
    std::vector<CoarseOffDiagonalEntry> rowEntriesBuffer;
    std::vector<std::uint8_t> rowEntryCounts;
};

template <typename IsActiveFunction, typename GetDiagonalFunction, typename GetBaseDiagonalFunction,
          typename ForEachNeighborFunction, typename EmitOffDiagonalFunction>
void accumulateCoarseCellRow(std::uint32_t coarseCell, const std::uint32_t* childOffsets,
                             const std::uint32_t* fineChildren, const std::uint32_t* parentCells,
                             bool trackBaseTransport, IsActiveFunction&& isFineActive,
                             GetDiagonalFunction&& getFineDiagonal, GetBaseDiagonalFunction&& getFineBaseDiagonal,
                             ForEachNeighborFunction&& forEachFineNeighbor, EmitOffDiagonalFunction&& emitOffDiagonal,
                             std::uint32_t& activeChildCountOut, double& diagonalSumOut, double& baseTransportSumOut) {
    activeChildCountOut = 0U;
    diagonalSumOut = 0.0;
    baseTransportSumOut = 0.0;
    const std::uint32_t childBegin = childOffsets[coarseCell];
    const std::uint32_t childEnd = childOffsets[coarseCell + 1U];
    for (std::uint32_t slot = childBegin; slot < childEnd; ++slot) {
        const std::uint32_t fineCell = fineChildren[slot];
        if (!isFineActive(fineCell)) {
            continue;
        }
        ++activeChildCountOut;
        diagonalSumOut += getFineDiagonal(fineCell);
        if (trackBaseTransport) {
            baseTransportSumOut += getFineBaseDiagonal(fineCell);
        }
        forEachFineNeighbor(fineCell, [&](std::uint32_t fineNeighbor, double weight) {
            if (!isFineActive(fineNeighbor)) {
                return;
            }
            const std::uint32_t coarseNeighbor = parentCells[fineNeighbor];
            if (coarseNeighbor == coarseCell) {
                diagonalSumOut += weight;
                if (trackBaseTransport) {
                    baseTransportSumOut += weight;
                }
            } else {
                emitOffDiagonal(coarseNeighbor, weight);
            }
        });
    }
}

template <typename IsActiveFunction, typename GetDiagonalFunction, typename GetBaseDiagonalFunction,
          typename ForEachNeighborFunction>
bool tryCoarsenLevelParallel(const sphericalMultigrid::SphericalHierarchyTransfer& transfer, bool trackBaseTransport,
                             SparseVoronoiCoarseMatrixLevel& coarseLevel, core::WorkQueue* workQueue,
                             IsActiveFunction&& isFineActive, GetDiagonalFunction&& getFineDiagonal,
                             GetBaseDiagonalFunction&& getFineBaseDiagonal,
                             ForEachNeighborFunction&& forEachFineNeighbor) {
    const std::uint32_t coarseCellCount = transfer.coarseCellCount;
    thread_local scratchMemory::ManagedThreadLocalScratch<ParallelCoarsenScratch> threadLocalScratchManaged{};
    auto& threadLocalScratch = threadLocalScratchManaged.get();
    threadLocalScratch.rowEntriesBuffer.resize(static_cast<std::size_t>(coarseCellCount) *
                                               parallelCoarsenRowSlotCapacity);
    threadLocalScratch.rowEntryCounts.assign(coarseCellCount, 0U);
    CoarseOffDiagonalEntry* const rowEntriesBase = threadLocalScratch.rowEntriesBuffer.data();
    std::uint8_t* const rowEntryCounts = threadLocalScratch.rowEntryCounts.data();

    const auto* childOffsets = transfer.fineChildrenOffsetsByCoarseCell.data();
    const auto* fineChildren = transfer.fineChildrenByCoarseCell.data();
    const auto* parentCells = transfer.parentCoarseCellByFineCell.data();

    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(coarseCellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(coarseCellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<std::uint8_t> chunkOverflowBuffer(chunkCount, 0U);
    std::uint8_t* const chunkOverflow = chunkOverflowBuffer.data();

    planetColumns::dispatchDeterministicChunks(
        coarseCellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            std::uint8_t localOverflow = 0U;
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const std::uint32_t coarseCell = static_cast<std::uint32_t>(index);
                CoarseOffDiagonalEntry* const rowSlots = rowEntriesBase + index * parallelCoarsenRowSlotCapacity;
                std::size_t slotCount = 0U;
                std::uint32_t activeChildCount = 0U;
                double diagonalSum = 0.0;
                double baseTransportSum = 0.0;
                accumulateCoarseCellRow(
                    coarseCell, childOffsets, fineChildren, parentCells, trackBaseTransport, isFineActive,
                    getFineDiagonal, getFineBaseDiagonal, forEachFineNeighbor,
                    [&](std::uint32_t coarseNeighbor, double weight) noexcept {
                        for (std::size_t existingIndex = 0U; existingIndex < slotCount; ++existingIndex) {
                            if (rowSlots[existingIndex].neighborCellIndex == coarseNeighbor) {
                                rowSlots[existingIndex].weight += weight;
                                return;
                            }
                        }
                        if (slotCount < parallelCoarsenRowSlotCapacity) {
                            rowSlots[slotCount] =
                                CoarseOffDiagonalEntry{.neighborCellIndex = coarseNeighbor, .weight = weight};
                            ++slotCount;
                        } else {
                            localOverflow = 1U;
                        }
                    },
                    activeChildCount, diagonalSum, baseTransportSum);
                if (activeChildCount == 0U) {
                    coarseLevel.activeCellMask[coarseCell] = 0U;
                    coarseLevel.diagonalWeights[coarseCell] = 1.0;
                    coarseLevel.baseTransportDiagonalWeights[coarseCell] = 1.0;
                    coarseLevel.inverseDiagonalWeights[coarseCell] = 1.0;
                    rowEntryCounts[coarseCell] = 0U;
                    continue;
                }
                std::sort(rowSlots, rowSlots + slotCount,
                          [](const CoarseOffDiagonalEntry& left, const CoarseOffDiagonalEntry& right) noexcept {
                              return left.neighborCellIndex < right.neighborCellIndex;
                          });
                std::size_t nonZeroCount = 0U;
                for (std::size_t entryIndex = 0U; entryIndex < slotCount; ++entryIndex) {
                    if (rowSlots[entryIndex].weight != 0.0) {
                        rowSlots[nonZeroCount++] = rowSlots[entryIndex];
                    }
                }
                rowEntryCounts[coarseCell] = static_cast<std::uint8_t>(nonZeroCount);
                coarseLevel.activeCellMask[coarseCell] = 1U;
                coarseLevel.diagonalWeights[coarseCell] = diagonalSum;
                coarseLevel.baseTransportDiagonalWeights[coarseCell] = baseTransportSum;
                coarseLevel.inverseDiagonalWeights[coarseCell] = detail::computeSafeInverseDiagonal(diagonalSum);
            }
            chunkOverflow[chunkIndex] = localOverflow;
        });

    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        if (chunkOverflow[chunkIndex] != 0U) {
            return false;
        }
    }

    std::uint32_t totalNonZeros = 0U;
    for (std::uint32_t coarseCell = 0U; coarseCell < coarseCellCount; ++coarseCell) {
        coarseLevel.rowOffsets[coarseCell] = totalNonZeros;
        totalNonZeros += static_cast<std::uint32_t>(rowEntryCounts[coarseCell]);
    }
    coarseLevel.rowOffsets[coarseCellCount] = totalNonZeros;
    coarseLevel.neighborCellIndices.resize(totalNonZeros);
    coarseLevel.offDiagonalWeights.resize(totalNonZeros);
    std::uint32_t* const neighborIndicesOut = coarseLevel.neighborCellIndices.data();
    double* const offDiagonalWeightsOut = coarseLevel.offDiagonalWeights.data();
    const std::uint32_t* const rowOffsets = coarseLevel.rowOffsets.data();

    planetColumns::dispatchDeterministicChunks(
        coarseCellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const std::uint8_t count = rowEntryCounts[index];
                if (count == 0U) {
                    continue;
                }
                const CoarseOffDiagonalEntry* const rowSlots = rowEntriesBase + index * parallelCoarsenRowSlotCapacity;
                const std::uint32_t writeBegin = rowOffsets[index];
                for (std::uint8_t slot = 0U; slot < count; ++slot) {
                    neighborIndicesOut[writeBegin + slot] = rowSlots[slot].neighborCellIndex;
                    offDiagonalWeightsOut[writeBegin + slot] = rowSlots[slot].weight;
                }
            }
        });
    detail::rescaleCoarseLevelSymmetricDiffusion(coarseLevel);
    return true;
}

template <typename IsActiveFunction, typename GetDiagonalFunction, typename GetBaseDiagonalFunction,
          typename ForEachNeighborFunction>
void coarsenLevelGeneric(const sphericalMultigrid::SphericalHierarchyTransfer& transfer, bool trackBaseTransport,
                         SparseVoronoiCoarseMatrixLevel& coarseLevel, core::WorkQueue* workQueue,
                         IsActiveFunction&& isFineActive, GetDiagonalFunction&& getFineDiagonal,
                         GetBaseDiagonalFunction&& getFineBaseDiagonal, ForEachNeighborFunction&& forEachFineNeighbor) {
    const std::uint32_t coarseCellCount = transfer.coarseCellCount;
    coarseLevel.cellCount = coarseCellCount;
    coarseLevel.diagonalWeights.assign(coarseCellCount, 1.0);
    coarseLevel.baseTransportDiagonalWeights.assign(coarseCellCount, 1.0);
    coarseLevel.inverseDiagonalWeights.assign(coarseCellCount, 1.0);
    coarseLevel.activeCellMask.assign(coarseCellCount, 0U);
    coarseLevel.rowOffsets.assign(static_cast<std::size_t>(coarseCellCount) + 1U, 0U);

    if (workQueue != nullptr && coarseCellCount >= parallelCoarsenMinimumCells &&
        tryCoarsenLevelParallel(transfer, trackBaseTransport, coarseLevel, workQueue, isFineActive, getFineDiagonal,
                                getFineBaseDiagonal, forEachFineNeighbor)) {
        return;
    }

    coarseLevel.neighborCellIndices.clear();
    coarseLevel.offDiagonalWeights.clear();
    coarseLevel.neighborCellIndices.reserve(static_cast<std::size_t>(coarseCellCount) * 8U);
    coarseLevel.offDiagonalWeights.reserve(static_cast<std::size_t>(coarseCellCount) * 8U);

    const auto* childOffsets = transfer.fineChildrenOffsetsByCoarseCell.data();
    const auto* fineChildren = transfer.fineChildrenByCoarseCell.data();
    const auto* parentCells = transfer.parentCoarseCellByFineCell.data();
    std::vector<CoarseOffDiagonalEntry> rowEntries;
    rowEntries.reserve(32U);

    for (std::uint32_t coarseCell = 0U; coarseCell < coarseCellCount; ++coarseCell) {
        rowEntries.clear();
        std::uint32_t activeChildCount = 0U;
        double diagonalSum = 0.0;
        double baseTransportSum = 0.0;
        accumulateCoarseCellRow(
            coarseCell, childOffsets, fineChildren, parentCells, trackBaseTransport, isFineActive, getFineDiagonal,
            getFineBaseDiagonal, forEachFineNeighbor,
            [&](std::uint32_t coarseNeighbor, double weight) {
                accumulateOffDiagonalEntry(rowEntries, coarseNeighbor, weight);
            },
            activeChildCount, diagonalSum, baseTransportSum);
        finalizeCoarseRow(coarseLevel, coarseCell, activeChildCount, diagonalSum, baseTransportSum, rowEntries);
    }
    coarseLevel.rowOffsets[coarseCellCount] = static_cast<std::uint32_t>(coarseLevel.neighborCellIndices.size());
    detail::rescaleCoarseLevelSymmetricDiffusion(coarseLevel);
}

} // namespace

bool buildSparseVoronoiMultigridHierarchy(const SparseVoronoiLinearSystem& finestSystem,
                                          std::uint32_t finestSubdivisionLevel,
                                          SparseVoronoiMultigridHierarchy& hierarchyOut,
                                          double coarseCorrectionOverrelaxation,
                                          std::span<const double> finestBaseTransportDiagonal,
                                          core::WorkQueue* workQueue) {
    hierarchyOut.topologyReady = false;
    hierarchyOut.hasBaseTransportDiagonal = false;
    if (finestSubdivisionLevel < 2U || finestSystem.cellCount == 0U) {
        return false;
    }
    if (!hierarchyOut.geometryHierarchy ||
        hierarchyOut.geometryHierarchy->finestSubdivisionLevel != finestSubdivisionLevel) {
        hierarchyOut.geometryHierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(finestSubdivisionLevel);
    }
    if (!hierarchyOut.geometryHierarchy ||
        hierarchyOut.geometryHierarchy->transfersToCoarser.size() + 1U != finestSubdivisionLevel ||
        hierarchyOut.geometryHierarchy->gridsByLevel.back()->totalCellCount != finestSystem.cellCount) {
        return false;
    }

    hierarchyOut.finestSubdivisionLevel = finestSubdivisionLevel;
    hierarchyOut.coarseCorrectionOverrelaxation = coarseCorrectionOverrelaxation;
    const std::size_t coarseCount = static_cast<std::size_t>(finestSubdivisionLevel) - 1U;
    hierarchyOut.coarseLevels.resize(coarseCount);
    const bool trackBaseTransport = finestBaseTransportDiagonal.size() == finestSystem.cellCount;
    const std::uint8_t* finestNeighborCounts = finestSystem.neighborCounts.data();
    const double* finestDiagonals = finestSystem.diagonalWeights.data();
    const auto* finestOffDiagonalRows = finestSystem.offDiagonalRows.data();

    coarsenLevelGeneric(
        hierarchyOut.geometryHierarchy->transfersToCoarser[coarseCount - 1U], trackBaseTransport,
        hierarchyOut.coarseLevels[coarseCount - 1U], workQueue,
        [&](std::uint32_t fineCell) noexcept {
            return finestNeighborCounts[fineCell] > 0U;
        },
        [&](std::uint32_t fineCell) noexcept {
            return finestDiagonals[fineCell];
        },
        [&](std::uint32_t fineCell) noexcept {
            return finestBaseTransportDiagonal[fineCell];
        },
        [&](std::uint32_t fineCell, auto&& visitNeighbor) {
            const std::uint8_t neighborCount = finestNeighborCounts[fineCell];
            const auto& row = finestOffDiagonalRows[fineCell];
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                visitNeighbor(row.neighborCellIndices[slot], row.offDiagonalWeights[slot]);
            }
        });

    for (std::size_t levelIndex = coarseCount - 1U; levelIndex-- > 0U;) {
        const auto& fineLevel = hierarchyOut.coarseLevels[levelIndex + 1U];
        coarsenLevelGeneric(
            hierarchyOut.geometryHierarchy->transfersToCoarser[levelIndex], trackBaseTransport,
            hierarchyOut.coarseLevels[levelIndex], workQueue,
            [&](std::uint32_t fineCell) noexcept {
                return fineLevel.activeCellMask[fineCell] != 0U;
            },
            [&](std::uint32_t fineCell) noexcept {
                return fineLevel.diagonalWeights[fineCell];
            },
            [&](std::uint32_t fineCell) noexcept {
                return fineLevel.baseTransportDiagonalWeights[fineCell];
            },
            [&](std::uint32_t fineCell, auto&& visitNeighbor) {
                for (std::uint32_t entry = fineLevel.rowOffsets[fineCell]; entry < fineLevel.rowOffsets[fineCell + 1U];
                     ++entry) {
                    visitNeighbor(fineLevel.neighborCellIndices[entry], fineLevel.offDiagonalWeights[entry]);
                }
            });
    }
    factorCoarsestVoronoiLevelPartialPivot(hierarchyOut.coarseLevels.front(), hierarchyOut.coarsestFactorization);
    hierarchyOut.hasBaseTransportDiagonal = trackBaseTransport;
    hierarchyOut.topologyReady = true;
    return true;
}

void refreshSparseVoronoiMultigridDiagonals(const SparseVoronoiLinearSystem& finestSystem,
                                            std::span<const double> finestBaseTransportDiagonal,
                                            SparseVoronoiMultigridHierarchy& hierarchyInOut,
                                            core::WorkQueue* workQueue) {
    if (!hierarchyInOut.hasBaseTransportDiagonal ||
        !isSparseVoronoiMultigridCompatible(&hierarchyInOut, finestSystem.cellCount) ||
        finestBaseTransportDiagonal.size() != finestSystem.cellCount) {
        return;
    }
    const std::size_t coarseCount = hierarchyInOut.coarseLevels.size();
    auto& currentLocalConductance = hierarchyInOut.diagonalRefreshScratchPrimary;
    auto& nextLocalConductance = hierarchyInOut.diagonalRefreshScratchSecondary;
    const std::uint8_t* finestNeighborCounts = finestSystem.neighborCounts.data();
    const double* finestDiagonals = finestSystem.diagonalWeights.data();

    const auto refreshCoarseLevel = [&](const sphericalMultigrid::SphericalHierarchyTransfer& transfer,
                                        SparseVoronoiCoarseMatrixLevel& coarseLevel,
                                        std::vector<double>& outputLocalConductance, auto&& readFineLocalConductance) {
        const std::uint32_t coarseCellCount = coarseLevel.cellCount;
        outputLocalConductance.resize(coarseCellCount);
        const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(coarseCellCount);
        core::WorkQueue* levelQueue = (coarseCellCount >= parallelCoarsenMinimumCells) ? workQueue : nullptr;
        planetColumns::dispatchDeterministicChunks(
            coarseCellCount, chunkSize, levelQueue,
            [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t index = beginIndex; index < endIndex; ++index) {
                    const std::uint32_t coarseCell = static_cast<std::uint32_t>(index);
                    if (coarseLevel.activeCellMask[coarseCell] == 0U) {
                        outputLocalConductance[coarseCell] = 0.0;
                        continue;
                    }
                    double localSum = 0.0;
                    const std::uint32_t childBegin = transfer.fineChildrenOffsetsByCoarseCell[coarseCell];
                    const std::uint32_t childEnd = transfer.fineChildrenOffsetsByCoarseCell[coarseCell + 1U];
                    for (std::uint32_t slot = childBegin; slot < childEnd; ++slot) {
                        localSum += readFineLocalConductance(transfer.fineChildrenByCoarseCell[slot]);
                    }
                    const double updatedDiagonal = coarseLevel.baseTransportDiagonalWeights[coarseCell] + localSum;
                    coarseLevel.diagonalWeights[coarseCell] = updatedDiagonal;
                    coarseLevel.inverseDiagonalWeights[coarseCell] =
                        detail::computeSafeInverseDiagonal(updatedDiagonal);
                    outputLocalConductance[coarseCell] = localSum;
                }
            });
    };

    refreshCoarseLevel(hierarchyInOut.geometryHierarchy->transfersToCoarser[coarseCount - 1U],
                       hierarchyInOut.coarseLevels[coarseCount - 1U], currentLocalConductance,
                       [&](std::uint32_t fineCell) noexcept {
                           return finestNeighborCounts[fineCell] > 0U
                                      ? (finestDiagonals[fineCell] - finestBaseTransportDiagonal[fineCell])
                                      : 0.0;
                       });
    for (std::size_t levelIndex = coarseCount - 1U; levelIndex-- > 0U;) {
        const auto& fineLevel = hierarchyInOut.coarseLevels[levelIndex + 1U];
        refreshCoarseLevel(
            hierarchyInOut.geometryHierarchy->transfersToCoarser[levelIndex], hierarchyInOut.coarseLevels[levelIndex],
            nextLocalConductance, [&](std::uint32_t fineCell) noexcept {
                return fineLevel.activeCellMask[fineCell] != 0U ? currentLocalConductance[fineCell] : 0.0;
            });
        currentLocalConductance.swap(nextLocalConductance);
    }
    factorCoarsestVoronoiLevelPartialPivot(hierarchyInOut.coarseLevels.front(), hierarchyInOut.coarsestFactorization);
}

} // namespace derivean::simulation::columnClimate
