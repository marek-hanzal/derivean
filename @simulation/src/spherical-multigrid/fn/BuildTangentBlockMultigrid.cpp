#include "spherical-multigrid/fn/BuildTangentBlockMultigrid.hpp"

#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "spherical-multigrid/fn/CoarsenTangentBlockMatrix.hpp"
#include "spherical-multigrid/fn/PackTangentBlockMultigridLevel.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>
#include <utility>

namespace derivean::simulation::sphericalMultigrid {

std::expected<void, std::string> rebuildTangentBlockMultigridHierarchy(
    const TangentBlockMatrixView& finestMatrix, std::uint32_t finestSubdivisionLevel, std::uint32_t coarseCycleCount,
    float smootherDampingFactor, TangentBlockMultigridHierarchy& hierarchyInOut,
    TangentBlockMultigridBuildScratch& buildScratchInOut, core::WorkQueue* workQueue) {
    const std::uint32_t finestCellCount = finestMatrix.cellCount;
    if (finestCellCount == 0U || finestMatrix.diagonalBlocks.size() != finestCellCount ||
        finestMatrix.rowOffsets.size() != static_cast<std::size_t>(finestCellCount) + 1U) {
        return std::unexpected("Tangent block multigrid received invalid finest matrix dimensions");
    }

    const bool topologyChanged = buildScratchInOut.cachedSubdivisionLevel != finestSubdivisionLevel ||
                                 buildScratchInOut.cachedFinestCellCount != finestCellCount ||
                                 buildScratchInOut.cachedFinestEntryCount != finestMatrix.offDiagonalBlocks.size() ||
                                 hierarchyInOut.finestLevel.cellCount != finestCellCount;

    hierarchyInOut.coarseCycleCount = std::clamp(coarseCycleCount, 1U, 2U);
    hierarchyInOut.smootherDampingFactor = smootherDampingFactor;
    buildScratchInOut.finestInverseDiagonalBlocks.resize(finestCellCount);
    std::atomic<std::uint32_t> firstFailedFinest{finestCellCount};
    const std::uint32_t invertChunkSize = detail::computeBuildChunkSize(finestCellCount);
    const std::size_t invertChunks =
        (static_cast<std::size_t>(finestCellCount) + invertChunkSize - 1U) / invertChunkSize;
    buildScratchInOut.chunkMaximumDiagonals.assign(invertChunks, 0.0);

    auto* finestInverseData = buildScratchInOut.finestInverseDiagonalBlocks.data();
    auto* chunkMaximaData = buildScratchInOut.chunkMaximumDiagonals.data();
    const auto invertRange = [&](std::size_t chunkIndex) noexcept {
        const std::uint32_t begin = static_cast<std::uint32_t>(chunkIndex * invertChunkSize);
        const std::uint32_t end =
            static_cast<std::uint32_t>(std::min<std::size_t>(begin + invertChunkSize, finestCellCount));
        double localMaximum = 0.0;
        for (std::uint32_t cell = begin; cell < end; ++cell) {
            const Block2x2& diagonal = finestMatrix.diagonalBlocks[cell];
            localMaximum = std::max(localMaximum, std::max(std::abs(diagonal[0]), std::abs(diagonal[3])));
            if (!invertSymmetricPositiveDefinite2x2(diagonal, finestInverseData[cell])) {
                std::uint32_t expected = firstFailedFinest.load(std::memory_order_relaxed);
                while (cell < expected &&
                       !firstFailedFinest.compare_exchange_weak(expected, cell, std::memory_order_relaxed)) {
                }
                return;
            }
        }
        chunkMaximaData[chunkIndex] = localMaximum;
    };
    if (workQueue != nullptr && finestCellCount >= detail::parallelBuildCellThreshold && invertChunks >= 2U) {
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
    for (const double value : buildScratchInOut.chunkMaximumDiagonals) {
        maximumDiagonal = std::max(maximumDiagonal, value);
    }
    int matrixExponent = 0;
    if (maximumDiagonal > 0.0 && std::isfinite(maximumDiagonal)) {
        (void)std::frexp(maximumDiagonal, &matrixExponent);
    }
    hierarchyInOut.matrixScale = std::ldexp(1.0, matrixExponent);
    hierarchyInOut.inverseMatrixScale = std::ldexp(1.0, -matrixExponent);
    detail::packScaledFloatLevelInPlace(finestMatrix, buildScratchInOut.finestInverseDiagonalBlocks,
                                        hierarchyInOut.matrixScale, hierarchyInOut.inverseMatrixScale, topologyChanged,
                                        hierarchyInOut.finestLevel, workQueue);

    if (finestSubdivisionLevel < 2U) {
        hierarchyInOut.coarseLevels.clear();
        hierarchyInOut.hasCoarsestCholesky = false;
        buildScratchInOut.cachedSubdivisionLevel = finestSubdivisionLevel;
        buildScratchInOut.cachedFinestCellCount = finestCellCount;
        buildScratchInOut.cachedFinestEntryCount = finestMatrix.offDiagonalBlocks.size();
        return {};
    }

    if (!hierarchyInOut.geometry || topologyChanged ||
        hierarchyInOut.geometry->transfersToCoarser.size() + 1U != finestSubdivisionLevel) {
        hierarchyInOut.geometry = acquireSphericalGridHierarchy(finestSubdivisionLevel);
    }
    if (!hierarchyInOut.geometry || hierarchyInOut.geometry->transfersToCoarser.size() + 1U != finestSubdivisionLevel) {
        return std::unexpected("Tangent block multigrid failed to acquire spherical grid hierarchy");
    }

    const std::size_t coarseLevelCount = static_cast<std::size_t>(finestSubdivisionLevel) - 1U;
    if (topologyChanged || buildScratchInOut.doubleCoarseLevels.size() != coarseLevelCount ||
        buildScratchInOut.fineSlotToCoarseEntryByLevel.size() != coarseLevelCount ||
        hierarchyInOut.coarseLevels.size() != coarseLevelCount) {
        buildScratchInOut.doubleCoarseLevels.resize(coarseLevelCount);
        buildScratchInOut.fineSlotToCoarseEntryByLevel.assign(coarseLevelCount, {});
        hierarchyInOut.coarseLevels.resize(coarseLevelCount);
    }

    TangentBlockMatrixView currentFineView = finestMatrix;
    for (std::size_t levelIndex = coarseLevelCount; levelIndex-- > 0U;) {
        auto coarsened =
            coarsenTangentBlockLevelInPlace(currentFineView, hierarchyInOut.geometry->transfersToCoarser[levelIndex],
                                            buildScratchInOut.doubleCoarseLevels[levelIndex],
                                            buildScratchInOut.fineSlotToCoarseEntryByLevel[levelIndex], workQueue);
        if (!coarsened) {
            buildScratchInOut.cachedSubdivisionLevel = 0U;
            return std::unexpected(std::move(coarsened.error()));
        }
        const auto& coarse = buildScratchInOut.doubleCoarseLevels[levelIndex];
        currentFineView = TangentBlockMatrixView{
            .cellCount = coarse.cellCount,
            .diagonalBlocks = coarse.diagonalBlocks,
            .rowOffsets = coarse.rowOffsets,
            .neighborCells = coarse.neighborCells,
            .offDiagonalBlocks = coarse.offDiagonalBlocks,
        };
        detail::packScaledFloatLevelInPlace(currentFineView, coarse.inverseDiagonalBlocks, hierarchyInOut.matrixScale,
                                            hierarchyInOut.inverseMatrixScale, topologyChanged,
                                            hierarchyInOut.coarseLevels[levelIndex], workQueue);
    }

    hierarchyInOut.hasCoarsestCholesky = detail::factorCoarsestTangentBlockLevel(
        buildScratchInOut.doubleCoarseLevels.front(), buildScratchInOut.coarsestLowerTriangle,
        hierarchyInOut.coarsestCholesky);
    buildScratchInOut.cachedSubdivisionLevel = finestSubdivisionLevel;
    buildScratchInOut.cachedFinestCellCount = finestCellCount;
    buildScratchInOut.cachedFinestEntryCount = finestMatrix.offDiagonalBlocks.size();
    return {};
}

std::expected<TangentBlockMultigridHierarchy, std::string> buildTangentBlockMultigridHierarchy(
    const TangentBlockMatrixView& finestMatrix, std::uint32_t finestSubdivisionLevel, std::uint32_t coarseCycleCount,
    core::WorkQueue* workQueue) {
    TangentBlockMultigridHierarchy hierarchy{};
    TangentBlockMultigridBuildScratch scratch{};
    auto rebuilt = rebuildTangentBlockMultigridHierarchy(finestMatrix, finestSubdivisionLevel, coarseCycleCount, 0.55F,
                                                         hierarchy, scratch, workQueue);
    if (!rebuilt) {
        return std::unexpected(std::move(rebuilt.error()));
    }
    return hierarchy;
}

} // namespace derivean::simulation::sphericalMultigrid
