#include "spherical-multigrid/fn/BuildTangentBlockMultigrid.hpp"

#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "spherical-multigrid/fn/CoarsenTangentBlockMatrix.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <atomic>
#include <format>
#include <utility>
#include <vector>

namespace derivean::simulation::sphericalMultigrid {
namespace {

[[nodiscard]] bool factorCoarsestTangentBlockLevel(const TangentBlockMultigridLevel& coarsestLevel,
                                                   DenseCholeskyFactor& factorOut) {
    const std::size_t scalarDimension = static_cast<std::size_t>(coarsestLevel.cellCount) * 2U;
    if (scalarDimension == 0U || scalarDimension > 512U) {
        return false;
    }
    const auto setLowerEntry = [&](std::vector<double>& lowerTriangle, std::size_t row, std::size_t column,
                                   double value) {
        if (column <= row) {
            lowerTriangle[(row * (row + 1U)) / 2U + column] = value;
        }
    };
    std::vector<double> lowerTriangle((scalarDimension * (scalarDimension + 1U)) / 2U, 0.0);
    for (std::uint32_t cell = 0U; cell < coarsestLevel.cellCount; ++cell) {
        const std::size_t baseRow = static_cast<std::size_t>(cell) * 2U;
        const Block2x2& diagonal = coarsestLevel.diagonalBlocks[cell];
        setLowerEntry(lowerTriangle, baseRow, baseRow, diagonal[0]);
        setLowerEntry(lowerTriangle, baseRow + 1U, baseRow, 0.5 * (diagonal[1] + diagonal[2]));
        setLowerEntry(lowerTriangle, baseRow + 1U, baseRow + 1U, diagonal[3]);

        const std::size_t begin = coarsestLevel.rowOffsets[cell];
        const std::size_t end = coarsestLevel.rowOffsets[static_cast<std::size_t>(cell) + 1U];
        for (std::size_t slot = begin; slot < end; ++slot) {
            const std::uint32_t neighbor = coarsestLevel.neighborCells[slot];
            if (neighbor >= cell) {
                continue;
            }
            const std::size_t baseColumn = static_cast<std::size_t>(neighbor) * 2U;
            const Block2x2& block = coarsestLevel.offDiagonalBlocks[slot];
            setLowerEntry(lowerTriangle, baseRow, baseColumn, block[0]);
            setLowerEntry(lowerTriangle, baseRow, baseColumn + 1U, block[1]);
            setLowerEntry(lowerTriangle, baseRow + 1U, baseColumn, block[2]);
            setLowerEntry(lowerTriangle, baseRow + 1U, baseColumn + 1U, block[3]);
        }
    }
    return factorDenseSymmetricPositiveDefinite(scalarDimension, lowerTriangle, factorOut);
}

} // namespace

std::expected<TangentBlockMultigridHierarchy, std::string> buildTangentBlockMultigridHierarchy(
    const TangentBlockMatrixView& finestMatrix, std::uint32_t finestSubdivisionLevel, std::uint32_t coarseCycleCount,
    core::WorkQueue* workQueue) {
    const std::uint32_t finestCellCount = finestMatrix.cellCount;
    if (finestCellCount == 0U || finestMatrix.diagonalBlocks.size() != finestCellCount ||
        finestMatrix.rowOffsets.size() != static_cast<std::size_t>(finestCellCount) + 1U) {
        return std::unexpected("Tangent block multigrid received invalid finest matrix dimensions");
    }

    TangentBlockMultigridHierarchy hierarchy{};
    hierarchy.coarseCycleCount = std::clamp(coarseCycleCount, 1U, 2U);
    hierarchy.finestInverseDiagonalBlocks.resize(finestCellCount);
    std::atomic<std::uint32_t> firstFailedFinest{finestCellCount};
    constexpr std::uint32_t invertChunkSize = 2048U;
    const std::size_t invertChunks =
        (static_cast<std::size_t>(finestCellCount) + invertChunkSize - 1U) / invertChunkSize;
    const auto invertRange = [&](std::size_t chunkIndex) noexcept {
        const std::uint32_t begin = static_cast<std::uint32_t>(chunkIndex * invertChunkSize);
        const std::uint32_t end =
            static_cast<std::uint32_t>(std::min<std::size_t>(begin + invertChunkSize, finestCellCount));
        for (std::uint32_t cell = begin; cell < end; ++cell) {
            if (!invertSymmetricPositiveDefinite2x2(finestMatrix.diagonalBlocks[cell],
                                                    hierarchy.finestInverseDiagonalBlocks[cell])) {
                std::uint32_t expected = firstFailedFinest.load(std::memory_order_relaxed);
                while (cell < expected &&
                       !firstFailedFinest.compare_exchange_weak(expected, cell, std::memory_order_relaxed)) {
                }
                return;
            }
        }
    };
    if (workQueue != nullptr && finestCellCount >= 16384U && invertChunks >= 2U) {
        workQueue->runBatch(invertChunks, invertRange);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < invertChunks; ++chunkIndex) {
            invertRange(chunkIndex);
        }
    }
    if (const std::uint32_t failed = firstFailedFinest.load(std::memory_order_relaxed); failed < finestCellCount) {
        return std::unexpected(
            std::format("Tangent block multigrid encountered non-SPD finest diagonal at cell {}", failed));
    }

    if (finestSubdivisionLevel < 2U) {
        return hierarchy;
    }

    hierarchy.geometry = acquireSphericalGridHierarchy(finestSubdivisionLevel);
    if (!hierarchy.geometry || hierarchy.geometry->transfersToCoarser.size() + 1U != finestSubdivisionLevel) {
        return std::unexpected("Tangent block multigrid failed to acquire spherical grid hierarchy");
    }

    const std::size_t coarseLevelCount = static_cast<std::size_t>(finestSubdivisionLevel) - 1U;
    hierarchy.coarseLevels.resize(coarseLevelCount);

    TangentBlockMatrixView currentFineView = finestMatrix;
    for (std::size_t levelIndex = coarseLevelCount; levelIndex-- > 0U;) {
        auto builtCoarse =
            coarsenTangentBlockLevel(currentFineView, hierarchy.geometry->transfersToCoarser[levelIndex], workQueue);
        if (!builtCoarse) {
            return std::unexpected(std::move(builtCoarse.error()));
        }
        hierarchy.coarseLevels[levelIndex] = std::move(*builtCoarse);
        const auto& coarse = hierarchy.coarseLevels[levelIndex];
        currentFineView = TangentBlockMatrixView{
            .cellCount = coarse.cellCount,
            .diagonalBlocks = coarse.diagonalBlocks,
            .rowOffsets = coarse.rowOffsets,
            .neighborCells = coarse.neighborCells,
            .offDiagonalBlocks = coarse.offDiagonalBlocks,
        };
    }

    hierarchy.hasCoarsestCholesky =
        factorCoarsestTangentBlockLevel(hierarchy.coarseLevels.front(), hierarchy.coarsestCholesky);
    return hierarchy;
}

} // namespace derivean::simulation::sphericalMultigrid
