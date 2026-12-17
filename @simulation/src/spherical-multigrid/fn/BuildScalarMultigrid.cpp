#include "spherical-multigrid/fn/BuildScalarMultigrid.hpp"

#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "spherical-multigrid/fn/CoarsenScalarMatrix.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <utility>
#include <vector>

namespace derivean::simulation::sphericalMultigrid {
namespace {

[[nodiscard]] bool factorCoarsestScalarLevel(const ScalarMultigridLevel& coarsestLevel,
                                             DenseCholeskyFactor& factorOut) {
    const std::size_t dimension = coarsestLevel.cellCount;
    if (dimension == 0U || dimension > 1024U) {
        return false;
    }
    std::vector<double> lowerTriangle((dimension * (dimension + 1U)) / 2U, 0.0);
    for (std::size_t row = 0U; row < dimension; ++row) {
        const std::size_t rowOffset = (row * (row + 1U)) / 2U;
        lowerTriangle[rowOffset + row] = coarsestLevel.diagonalEntries[row];
        const std::size_t begin = coarsestLevel.rowOffsets[row];
        const std::size_t lowerEnd = coarsestLevel.lowerTriangleEnds[row];
        for (std::size_t slot = begin; slot < lowerEnd; ++slot) {
            const std::size_t column = coarsestLevel.neighborCells[slot];
            lowerTriangle[rowOffset + column] = -coarsestLevel.neighborConductances[slot];
        }
    }
    return factorDenseSymmetricPositiveDefinite(dimension, lowerTriangle, factorOut);
}

} // namespace

std::expected<ScalarMultigridHierarchy, std::string> buildScalarMultigridHierarchy(const ScalarMatrixView& finestMatrix,
                                                                                   std::uint32_t finestSubdivisionLevel,
                                                                                   std::uint32_t coarseCycleCount,
                                                                                   core::WorkQueue* workQueue) {
    const std::size_t finestCells = finestMatrix.cellCount;
    if (finestCells == 0U || finestMatrix.diagonalEntries.size() != finestCells ||
        finestMatrix.rowOffsets.size() != finestCells + 1U) {
        return std::unexpected("Scalar multigrid received invalid finest matrix dimensions");
    }

    ScalarMultigridHierarchy hierarchy{};
    hierarchy.radialLayerCount = std::max<std::uint32_t>(finestMatrix.radialLayerCount, 1U);
    hierarchy.hasCentralCore = finestMatrix.hasCentralCore;
    hierarchy.coarseCycleCount = std::clamp(coarseCycleCount, 1U, 2U);
    hierarchy.finestInverseDiagonalEntries.resize(finestCells);
    hierarchy.finestLowerTriangleEnds.resize(finestCells);

    std::atomic<std::size_t> firstInvalidCell{finestCells};
    const auto prepareFinestRows = [&](std::size_t beginRow, std::size_t endRow) noexcept {
        for (std::size_t row = beginRow; row < endRow; ++row) {
            const double diagonal = finestMatrix.diagonalEntries[row];
            if (!(diagonal > 0.0) || !std::isfinite(diagonal)) {
                std::size_t expected = firstInvalidCell.load(std::memory_order_relaxed);
                while (row < expected &&
                       !firstInvalidCell.compare_exchange_weak(expected, row, std::memory_order_relaxed)) {
                }
                return;
            }
            hierarchy.finestInverseDiagonalEntries[row] = 1.0 / diagonal;
            const std::size_t begin = finestMatrix.rowOffsets[row];
            const std::size_t end = finestMatrix.rowOffsets[row + 1U];
            std::size_t lowerEnd = begin;
            while (lowerEnd < end && finestMatrix.neighborCells[lowerEnd] < static_cast<std::uint32_t>(row)) {
                ++lowerEnd;
            }
            hierarchy.finestLowerTriangleEnds[row] = lowerEnd;
        }
    };
    constexpr std::size_t finestPrepChunkSize = 4096U;
    if (workQueue != nullptr && finestCells >= 16384U) {
        const std::size_t chunkCount = (finestCells + finestPrepChunkSize - 1U) / finestPrepChunkSize;
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
            const std::size_t beginRow = chunkIndex * finestPrepChunkSize;
            const std::size_t endRow = std::min(beginRow + finestPrepChunkSize, finestCells);
            prepareFinestRows(beginRow, endRow);
        });
    } else {
        prepareFinestRows(0U, finestCells);
    }
    if (const std::size_t failed = firstInvalidCell.load(std::memory_order_relaxed); failed < finestCells) {
        return std::unexpected(std::format("Scalar multigrid encountered invalid diagonal at cell {}", failed));
    }

    if (finestSubdivisionLevel < 2U) {
        return hierarchy;
    }
    hierarchy.geometry = acquireSphericalGridHierarchy(finestSubdivisionLevel);
    if (!hierarchy.geometry || hierarchy.geometry->transfersToCoarser.size() + 1U != finestSubdivisionLevel) {
        return std::unexpected("Scalar multigrid failed to acquire spherical grid hierarchy");
    }

    const std::size_t coarseLevelCount = static_cast<std::size_t>(finestSubdivisionLevel) - 1U;
    hierarchy.coarseLevels.resize(coarseLevelCount);
    ScalarMatrixView currentFineView = finestMatrix;
    for (std::size_t levelIndex = coarseLevelCount; levelIndex-- > 0U;) {
        auto builtCoarse =
            coarsenScalarLevel(currentFineView, hierarchy.geometry->transfersToCoarser[levelIndex], workQueue);
        if (!builtCoarse) {
            return std::unexpected(std::move(builtCoarse.error()));
        }
        hierarchy.coarseLevels[levelIndex] = std::move(*builtCoarse);
        const auto& coarse = hierarchy.coarseLevels[levelIndex];
        currentFineView = ScalarMatrixView{
            .cellCount = coarse.cellCount,
            .columnCount = coarse.columnCount,
            .radialLayerCount = hierarchy.radialLayerCount,
            .hasCentralCore = hierarchy.hasCentralCore,
            .conductanceScale = 1.0,
            .diagonalEntries = coarse.diagonalEntries,
            .rowOffsets = coarse.rowOffsets,
            .neighborCells = coarse.neighborCells,
            .neighborConductances = coarse.neighborConductances,
        };
    }

    hierarchy.hasCoarsestCholesky =
        factorCoarsestScalarLevel(hierarchy.coarseLevels.front(), hierarchy.coarsestCholesky);
    return hierarchy;
}

} // namespace derivean::simulation::sphericalMultigrid
