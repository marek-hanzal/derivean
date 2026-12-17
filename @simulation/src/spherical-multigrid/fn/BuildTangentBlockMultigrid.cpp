// Cohesive 2x2 tangent-block multigrid hierarchy builder (257 lines): constructs exact double Galerkin coarse levels
// and dense Cholesky coarsest factor, then packs power-of-two-scaled single-precision CSR smoother operators.
#include "spherical-multigrid/fn/BuildTangentBlockMultigrid.hpp"

#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "spherical-multigrid/fn/CoarsenTangentBlockMatrix.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <utility>
#include <vector>

namespace derivean::simulation::sphericalMultigrid {
namespace {

[[nodiscard]] Block2x2Float scaleBlockToFloat(const Block2x2& block, double scaleFactor) noexcept {
    return Block2x2Float{
        static_cast<float>(block[0] * scaleFactor),
        static_cast<float>(block[1] * scaleFactor),
        static_cast<float>(block[2] * scaleFactor),
        static_cast<float>(block[3] * scaleFactor),
    };
}

void packScaledFloatMatrixEntries(const TangentBlockMatrixView& matrix, double inverseMatrixScale,
                                  std::vector<Block2x2Float>& diagonalBlocksOut,
                                  std::vector<Block2x2Float>& offDiagonalBlocksOut, core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = matrix.cellCount;
    const std::size_t entryCount = matrix.offDiagonalBlocks.size();
    diagonalBlocksOut.resize(cellCount);
    offDiagonalBlocksOut.resize(entryCount);

    constexpr std::uint32_t cellChunkSize = 4096U;
    const std::size_t cellChunks = (static_cast<std::size_t>(cellCount) + cellChunkSize - 1U) / cellChunkSize;
    const auto packDiagonals = [&](std::size_t chunkIndex) noexcept {
        const std::uint32_t begin = static_cast<std::uint32_t>(chunkIndex * cellChunkSize);
        const std::uint32_t end = static_cast<std::uint32_t>(
            std::min<std::size_t>(static_cast<std::size_t>(begin) + cellChunkSize, cellCount));
        for (std::uint32_t cell = begin; cell < end; ++cell) {
            diagonalBlocksOut[cell] = scaleBlockToFloat(matrix.diagonalBlocks[cell], inverseMatrixScale);
        }
    };
    if (workQueue != nullptr && cellCount >= 16384U && cellChunks >= 2U) {
        workQueue->runBatch(cellChunks, packDiagonals);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < cellChunks; ++chunkIndex) {
            packDiagonals(chunkIndex);
        }
    }

    constexpr std::size_t entryChunkSize = 16384U;
    const std::size_t entryChunks = (entryCount + entryChunkSize - 1U) / entryChunkSize;
    const auto packOffDiagonals = [&](std::size_t chunkIndex) noexcept {
        const std::size_t begin = chunkIndex * entryChunkSize;
        const std::size_t end = std::min(begin + entryChunkSize, entryCount);
        for (std::size_t slot = begin; slot < end; ++slot) {
            offDiagonalBlocksOut[slot] = scaleBlockToFloat(matrix.offDiagonalBlocks[slot], inverseMatrixScale);
        }
    };
    if (workQueue != nullptr && entryCount >= 32768U && entryChunks >= 2U) {
        workQueue->runBatch(entryChunks, packOffDiagonals);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < entryChunks; ++chunkIndex) {
            packOffDiagonals(chunkIndex);
        }
    }
}

[[nodiscard]] ScaledFloatTangentBlockMatrix packScaledFloatLevel(const TangentBlockMatrixView& matrix,
                                                                 std::span<const Block2x2> inverseDiagonalBlocks,
                                                                 double matrixScale, double inverseMatrixScale,
                                                                 core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = matrix.cellCount;
    ScaledFloatTangentBlockMatrix packed{};
    packed.cellCount = cellCount;
    packed.inverseDiagonalBlocks.resize(cellCount);
    packed.rowOffsets.resize(static_cast<std::size_t>(cellCount) + 1U);
    packed.neighborCells.assign(matrix.neighborCells.begin(), matrix.neighborCells.end());
    packScaledFloatMatrixEntries(matrix, inverseMatrixScale, packed.diagonalBlocks, packed.offDiagonalBlocks,
                                 workQueue);

    constexpr std::uint32_t packChunkSize = 4096U;
    const auto packMetadata = [&](std::size_t chunkIndex) noexcept {
        const std::uint32_t begin = static_cast<std::uint32_t>(chunkIndex * packChunkSize);
        const std::uint32_t end = static_cast<std::uint32_t>(
            std::min<std::size_t>(static_cast<std::size_t>(begin) + packChunkSize, cellCount));
        for (std::uint32_t cell = begin; cell < end; ++cell) {
            packed.inverseDiagonalBlocks[cell] = scaleBlockToFloat(inverseDiagonalBlocks[cell], matrixScale);
            packed.rowOffsets[cell] = static_cast<std::uint32_t>(matrix.rowOffsets[cell]);
        }
    };
    const std::size_t cellChunks = (static_cast<std::size_t>(cellCount) + packChunkSize - 1U) / packChunkSize;
    if (workQueue != nullptr && cellCount >= 16384U && cellChunks >= 2U) {
        workQueue->runBatch(cellChunks, packMetadata);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < cellChunks; ++chunkIndex) {
            packMetadata(chunkIndex);
        }
    }
    packed.rowOffsets[cellCount] = static_cast<std::uint32_t>(matrix.rowOffsets[cellCount]);
    return packed;
}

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
    std::vector<Block2x2> finestInverseDiagonalBlocks(finestCellCount);
    std::atomic<std::uint32_t> firstFailedFinest{finestCellCount};
    constexpr std::uint32_t invertChunkSize = 2048U;
    const std::size_t invertChunks =
        (static_cast<std::size_t>(finestCellCount) + invertChunkSize - 1U) / invertChunkSize;
    std::vector<double> chunkMaximumDiagonals(invertChunks, 0.0);
    const auto invertRange = [&](std::size_t chunkIndex) noexcept {
        const std::uint32_t begin = static_cast<std::uint32_t>(chunkIndex * invertChunkSize);
        const std::uint32_t end =
            static_cast<std::uint32_t>(std::min<std::size_t>(begin + invertChunkSize, finestCellCount));
        double localMaximum = 0.0;
        for (std::uint32_t cell = begin; cell < end; ++cell) {
            const Block2x2& diagonal = finestMatrix.diagonalBlocks[cell];
            localMaximum = std::max(localMaximum, std::max(std::abs(diagonal[0]), std::abs(diagonal[3])));
            if (!invertSymmetricPositiveDefinite2x2(diagonal, finestInverseDiagonalBlocks[cell])) {
                std::uint32_t expected = firstFailedFinest.load(std::memory_order_relaxed);
                while (cell < expected &&
                       !firstFailedFinest.compare_exchange_weak(expected, cell, std::memory_order_relaxed)) {
                }
                return;
            }
        }
        chunkMaximumDiagonals[chunkIndex] = localMaximum;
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

    double maximumDiagonal = 0.0;
    for (const double value : chunkMaximumDiagonals) {
        maximumDiagonal = std::max(maximumDiagonal, value);
    }
    int matrixExponent = 0;
    if (maximumDiagonal > 0.0 && std::isfinite(maximumDiagonal)) {
        (void)std::frexp(maximumDiagonal, &matrixExponent);
    }
    hierarchy.matrixScale = std::ldexp(1.0, matrixExponent);
    hierarchy.inverseMatrixScale = std::ldexp(1.0, -matrixExponent);
    hierarchy.finestLevel = packScaledFloatLevel(finestMatrix, finestInverseDiagonalBlocks, hierarchy.matrixScale,
                                                 hierarchy.inverseMatrixScale, workQueue);

    if (finestSubdivisionLevel < 2U) {
        return hierarchy;
    }

    hierarchy.geometry = acquireSphericalGridHierarchy(finestSubdivisionLevel);
    if (!hierarchy.geometry || hierarchy.geometry->transfersToCoarser.size() + 1U != finestSubdivisionLevel) {
        return std::unexpected("Tangent block multigrid failed to acquire spherical grid hierarchy");
    }

    const std::size_t coarseLevelCount = static_cast<std::size_t>(finestSubdivisionLevel) - 1U;
    std::vector<TangentBlockMultigridLevel> doubleCoarseLevels(coarseLevelCount);
    hierarchy.coarseLevels.resize(coarseLevelCount);

    TangentBlockMatrixView currentFineView = finestMatrix;
    for (std::size_t levelIndex = coarseLevelCount; levelIndex-- > 0U;) {
        auto builtCoarse =
            coarsenTangentBlockLevel(currentFineView, hierarchy.geometry->transfersToCoarser[levelIndex], workQueue);
        if (!builtCoarse) {
            return std::unexpected(std::move(builtCoarse.error()));
        }
        doubleCoarseLevels[levelIndex] = std::move(*builtCoarse);
        const auto& coarse = doubleCoarseLevels[levelIndex];
        currentFineView = TangentBlockMatrixView{
            .cellCount = coarse.cellCount,
            .diagonalBlocks = coarse.diagonalBlocks,
            .rowOffsets = coarse.rowOffsets,
            .neighborCells = coarse.neighborCells,
            .offDiagonalBlocks = coarse.offDiagonalBlocks,
        };
        hierarchy.coarseLevels[levelIndex] =
            packScaledFloatLevel(currentFineView, coarse.inverseDiagonalBlocks, hierarchy.matrixScale,
                                 hierarchy.inverseMatrixScale, workQueue);
    }

    hierarchy.hasCoarsestCholesky =
        factorCoarsestTangentBlockLevel(doubleCoarseLevels.front(), hierarchy.coarsestCholesky);
    return hierarchy;
}

void refreshTangentBlockFinestFloatEntries(const TangentBlockMatrixView& finestMatrix,
                                           TangentBlockMultigridHierarchy& hierarchyInOut, core::WorkQueue* workQueue) {
    if (finestMatrix.cellCount != hierarchyInOut.finestLevel.cellCount ||
        finestMatrix.offDiagonalBlocks.size() != hierarchyInOut.finestLevel.offDiagonalBlocks.size()) {
        return;
    }
    packScaledFloatMatrixEntries(finestMatrix, hierarchyInOut.inverseMatrixScale,
                                 hierarchyInOut.finestLevel.diagonalBlocks,
                                 hierarchyInOut.finestLevel.offDiagonalBlocks, workQueue);
}

} // namespace derivean::simulation::sphericalMultigrid
