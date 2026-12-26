#include "column-climate/fn/BuildSparseVoronoiMultigrid.hpp"

#include "column-climate/fn/ApplySparseVoronoiMultigridCycle.hpp"
#include "column-climate/fn/CoarsestVoronoiLinearSolver.hpp"
#include "column-climate/fn/RescaleSparseVoronoiCoarseDiffusion.hpp"
#include "column-climate/fn/SparseVoronoiSolverPrimitives.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"

#include <algorithm>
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

template <typename IsActiveFunction, typename GetDiagonalFunction, typename GetBaseDiagonalFunction,
          typename ForEachNeighborFunction>
void coarsenLevelGeneric(const sphericalMultigrid::SphericalHierarchyTransfer& transfer, bool trackBaseTransport,
                         SparseVoronoiCoarseMatrixLevel& coarseLevel, IsActiveFunction&& isFineActive,
                         GetDiagonalFunction&& getFineDiagonal, GetBaseDiagonalFunction&& getFineBaseDiagonal,
                         ForEachNeighborFunction&& forEachFineNeighbor) {
    const std::uint32_t coarseCellCount = transfer.coarseCellCount;
    coarseLevel.cellCount = coarseCellCount;
    coarseLevel.diagonalWeights.assign(coarseCellCount, 1.0);
    coarseLevel.baseTransportDiagonalWeights.assign(coarseCellCount, 1.0);
    coarseLevel.inverseDiagonalWeights.assign(coarseCellCount, 1.0);
    coarseLevel.activeCellMask.assign(coarseCellCount, 0U);
    coarseLevel.rowOffsets.assign(static_cast<std::size_t>(coarseCellCount) + 1U, 0U);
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
        const std::uint32_t childBegin = childOffsets[coarseCell];
        const std::uint32_t childEnd = childOffsets[coarseCell + 1U];
        for (std::uint32_t slot = childBegin; slot < childEnd; ++slot) {
            const std::uint32_t fineCell = fineChildren[slot];
            if (!isFineActive(fineCell)) {
                continue;
            }
            ++activeChildCount;
            diagonalSum += getFineDiagonal(fineCell);
            if (trackBaseTransport) {
                baseTransportSum += getFineBaseDiagonal(fineCell);
            }
            forEachFineNeighbor(fineCell, [&](std::uint32_t fineNeighbor, double weight) {
                if (!isFineActive(fineNeighbor)) {
                    return;
                }
                const std::uint32_t coarseNeighbor = parentCells[fineNeighbor];
                if (coarseNeighbor == coarseCell) {
                    diagonalSum += weight;
                    if (trackBaseTransport) {
                        baseTransportSum += weight;
                    }
                } else {
                    accumulateOffDiagonalEntry(rowEntries, coarseNeighbor, weight);
                }
            });
        }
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
                                          std::span<const double> finestBaseTransportDiagonal) {
    hierarchyOut.topologyReady = false;
    hierarchyOut.hasBaseTransportDiagonal = false;
    if (finestSubdivisionLevel < 2U || finestSystem.rows.empty()) {
        return false;
    }
    if (!hierarchyOut.geometryHierarchy ||
        hierarchyOut.geometryHierarchy->finestSubdivisionLevel != finestSubdivisionLevel) {
        hierarchyOut.geometryHierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(finestSubdivisionLevel);
    }
    if (!hierarchyOut.geometryHierarchy ||
        hierarchyOut.geometryHierarchy->transfersToCoarser.size() + 1U != finestSubdivisionLevel ||
        hierarchyOut.geometryHierarchy->gridsByLevel.back()->totalCellCount != finestSystem.rows.size()) {
        return false;
    }

    hierarchyOut.finestSubdivisionLevel = finestSubdivisionLevel;
    hierarchyOut.coarseCorrectionOverrelaxation = coarseCorrectionOverrelaxation;
    const std::size_t coarseCount = static_cast<std::size_t>(finestSubdivisionLevel) - 1U;
    hierarchyOut.coarseLevels.resize(coarseCount);
    const bool trackBaseTransport = finestBaseTransportDiagonal.size() == finestSystem.rows.size();
    const auto* finestRows = finestSystem.rows.data();

    coarsenLevelGeneric(
        hierarchyOut.geometryHierarchy->transfersToCoarser[coarseCount - 1U], trackBaseTransport,
        hierarchyOut.coarseLevels[coarseCount - 1U],
        [&](std::uint32_t fineCell) noexcept {
            return finestRows[fineCell].neighborCount > 0U;
        },
        [&](std::uint32_t fineCell) noexcept {
            return finestRows[fineCell].diagonalWeight;
        },
        [&](std::uint32_t fineCell) noexcept {
            return finestBaseTransportDiagonal[fineCell];
        },
        [&](std::uint32_t fineCell, auto&& visitNeighbor) {
            const auto& row = finestRows[fineCell];
            for (std::uint8_t slot = 0U; slot < row.neighborCount; ++slot) {
                visitNeighbor(row.neighborCellIndices[slot], row.offDiagonalWeights[slot]);
            }
        });

    for (std::size_t levelIndex = coarseCount - 1U; levelIndex-- > 0U;) {
        const auto& fineLevel = hierarchyOut.coarseLevels[levelIndex + 1U];
        coarsenLevelGeneric(
            hierarchyOut.geometryHierarchy->transfersToCoarser[levelIndex], trackBaseTransport,
            hierarchyOut.coarseLevels[levelIndex],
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
                                            SparseVoronoiMultigridHierarchy& hierarchyInOut) {
    if (!hierarchyInOut.hasBaseTransportDiagonal ||
        !isSparseVoronoiMultigridCompatible(&hierarchyInOut, finestSystem.rows.size()) ||
        finestBaseTransportDiagonal.size() != finestSystem.rows.size()) {
        return;
    }
    const std::size_t coarseCount = hierarchyInOut.coarseLevels.size();
    auto& currentLocalConductance = hierarchyInOut.diagonalRefreshScratchPrimary;
    auto& nextLocalConductance = hierarchyInOut.diagonalRefreshScratchSecondary;
    const auto* rows = finestSystem.rows.data();

    const auto refreshCoarseLevel = [&](const sphericalMultigrid::SphericalHierarchyTransfer& transfer,
                                        SparseVoronoiCoarseMatrixLevel& coarseLevel,
                                        std::vector<double>& outputLocalConductance, auto&& readFineLocalConductance) {
        outputLocalConductance.resize(coarseLevel.cellCount);
        for (std::uint32_t coarseCell = 0U; coarseCell < coarseLevel.cellCount; ++coarseCell) {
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
            coarseLevel.inverseDiagonalWeights[coarseCell] = detail::computeSafeInverseDiagonal(updatedDiagonal);
            outputLocalConductance[coarseCell] = localSum;
        }
    };

    refreshCoarseLevel(hierarchyInOut.geometryHierarchy->transfersToCoarser[coarseCount - 1U],
                       hierarchyInOut.coarseLevels[coarseCount - 1U], currentLocalConductance,
                       [&](std::uint32_t fineCell) noexcept {
                           return rows[fineCell].neighborCount > 0U
                                      ? (rows[fineCell].diagonalWeight - finestBaseTransportDiagonal[fineCell])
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
