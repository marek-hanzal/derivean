// Cohesive 2x2 tangent-block spherical multigrid builder (~285 lines): constructs and updates in place exact double
// Galerkin coarse levels and dense Cholesky coarsest factor, then packs mutually consistent power-of-two-scaled
// single-precision CSR smoother operators in a single per-level parallel pass.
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

constexpr std::uint32_t parallelBuildCellThreshold = 4096U;

[[nodiscard]] constexpr std::uint32_t computeBuildChunkSize(std::uint32_t cellCount) noexcept {
    if (cellCount >= 16384U) {
        return 1707U;
    }
    if (cellCount >= 8192U) {
        return 854U;
    }
    return 256U;
}

[[nodiscard]] Block2x2Float scaleBlockToFloat(const Block2x2& block, double scaleFactor) noexcept {
    return Block2x2Float{
        static_cast<float>(block[0] * scaleFactor),
        static_cast<float>(block[1] * scaleFactor),
        static_cast<float>(block[2] * scaleFactor),
        static_cast<float>(block[3] * scaleFactor),
    };
}

void packScaledFloatLevelInPlace(const TangentBlockMatrixView& matrix, std::span<const Block2x2> inverseDiagonalBlocks,
                                 double matrixScale, double inverseMatrixScale, bool copyTopology,
                                 ScaledFloatTangentBlockMatrix& packedOut, core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = matrix.cellCount;
    const std::size_t entryCount = matrix.offDiagonalBlocks.size();
    const bool needTopologyCopy = copyTopology || packedOut.cellCount != cellCount ||
                                  packedOut.rowOffsets.size() != static_cast<std::size_t>(cellCount) + 1U ||
                                  packedOut.neighborCells.size() != entryCount;
    packedOut.cellCount = cellCount;
    packedOut.diagonalBlocks.resize(cellCount);
    packedOut.inverseDiagonalBlocks.resize(cellCount);
    packedOut.offDiagonalBlocks.resize(entryCount);
    if (needTopologyCopy) {
        packedOut.rowOffsets.resize(static_cast<std::size_t>(cellCount) + 1U);
        packedOut.neighborCells.resize(entryCount);
        packedOut.rowOffsets[cellCount] = static_cast<std::uint32_t>(matrix.rowOffsets[cellCount]);
    }

    const auto* diagonalSource = matrix.diagonalBlocks.data();
    const auto* inverseSource = inverseDiagonalBlocks.data();
    const auto* rowOffsetSource = matrix.rowOffsets.data();
    const auto* neighborSource = matrix.neighborCells.data();
    const auto* offDiagonalSource = matrix.offDiagonalBlocks.data();
    auto* diagonalDestination = packedOut.diagonalBlocks.data();
    auto* inverseDestination = packedOut.inverseDiagonalBlocks.data();
    auto* rowOffsetDestination = packedOut.rowOffsets.data();
    auto* neighborDestination = packedOut.neighborCells.data();
    auto* offDiagonalDestination = packedOut.offDiagonalBlocks.data();

    const std::uint32_t chunkSize = computeBuildChunkSize(cellCount);
    const std::size_t chunkCount = (static_cast<std::size_t>(cellCount) + chunkSize - 1U) / chunkSize;
    const auto packChunk = [&](std::size_t chunkIndex) noexcept {
        const std::uint32_t begin = static_cast<std::uint32_t>(chunkIndex * chunkSize);
        const std::uint32_t end =
            static_cast<std::uint32_t>(std::min<std::size_t>(static_cast<std::size_t>(begin) + chunkSize, cellCount));
        if (needTopologyCopy) {
            for (std::uint32_t cell = begin; cell < end; ++cell) {
                diagonalDestination[cell] = scaleBlockToFloat(diagonalSource[cell], inverseMatrixScale);
                inverseDestination[cell] = scaleBlockToFloat(inverseSource[cell], matrixScale);
                const std::size_t rowBegin = rowOffsetSource[cell];
                const std::size_t rowEnd = rowOffsetSource[static_cast<std::size_t>(cell) + 1U];
                rowOffsetDestination[cell] = static_cast<std::uint32_t>(rowBegin);
                for (std::size_t slot = rowBegin; slot < rowEnd; ++slot) {
                    neighborDestination[slot] = neighborSource[slot];
                    offDiagonalDestination[slot] = scaleBlockToFloat(offDiagonalSource[slot], inverseMatrixScale);
                }
            }
        } else {
            for (std::uint32_t cell = begin; cell < end; ++cell) {
                diagonalDestination[cell] = scaleBlockToFloat(diagonalSource[cell], inverseMatrixScale);
                inverseDestination[cell] = scaleBlockToFloat(inverseSource[cell], matrixScale);
            }
            const std::size_t entryBegin = rowOffsetSource[begin];
            const std::size_t entryEnd = rowOffsetSource[end];
            for (std::size_t slot = entryBegin; slot < entryEnd; ++slot) {
                offDiagonalDestination[slot] = scaleBlockToFloat(offDiagonalSource[slot], inverseMatrixScale);
            }
        }
    };
    if (workQueue != nullptr && cellCount >= parallelBuildCellThreshold && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, packChunk);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            packChunk(chunkIndex);
        }
    }
}

[[nodiscard]] bool factorCoarsestTangentBlockLevel(const TangentBlockMultigridLevel& coarsestLevel,
                                                   std::vector<double>& lowerTriangleScratch,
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
    lowerTriangleScratch.assign((scalarDimension * (scalarDimension + 1U)) / 2U, 0.0);
    for (std::uint32_t cell = 0U; cell < coarsestLevel.cellCount; ++cell) {
        const std::size_t baseRow = static_cast<std::size_t>(cell) * 2U;
        const Block2x2& diagonal = coarsestLevel.diagonalBlocks[cell];
        setLowerEntry(lowerTriangleScratch, baseRow, baseRow, diagonal[0]);
        setLowerEntry(lowerTriangleScratch, baseRow + 1U, baseRow, 0.5 * (diagonal[1] + diagonal[2]));
        setLowerEntry(lowerTriangleScratch, baseRow + 1U, baseRow + 1U, diagonal[3]);

        const std::size_t begin = coarsestLevel.rowOffsets[cell];
        const std::size_t end = coarsestLevel.rowOffsets[static_cast<std::size_t>(cell) + 1U];
        for (std::size_t slot = begin; slot < end; ++slot) {
            const std::uint32_t neighbor = coarsestLevel.neighborCells[slot];
            if (neighbor >= cell) {
                continue;
            }
            const std::size_t baseColumn = static_cast<std::size_t>(neighbor) * 2U;
            const Block2x2& block = coarsestLevel.offDiagonalBlocks[slot];
            setLowerEntry(lowerTriangleScratch, baseRow, baseColumn, block[0]);
            setLowerEntry(lowerTriangleScratch, baseRow, baseColumn + 1U, block[1]);
            setLowerEntry(lowerTriangleScratch, baseRow + 1U, baseColumn, block[2]);
            setLowerEntry(lowerTriangleScratch, baseRow + 1U, baseColumn + 1U, block[3]);
        }
    }
    return factorDenseSymmetricPositiveDefinite(scalarDimension, lowerTriangleScratch, factorOut);
}

} // namespace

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
    const std::uint32_t invertChunkSize = computeBuildChunkSize(finestCellCount);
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
    if (workQueue != nullptr && finestCellCount >= parallelBuildCellThreshold && invertChunks >= 2U) {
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
    packScaledFloatLevelInPlace(finestMatrix, buildScratchInOut.finestInverseDiagonalBlocks, hierarchyInOut.matrixScale,
                                hierarchyInOut.inverseMatrixScale, topologyChanged, hierarchyInOut.finestLevel,
                                workQueue);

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
        packScaledFloatLevelInPlace(currentFineView, coarse.inverseDiagonalBlocks, hierarchyInOut.matrixScale,
                                    hierarchyInOut.inverseMatrixScale, topologyChanged,
                                    hierarchyInOut.coarseLevels[levelIndex], workQueue);
    }

    hierarchyInOut.hasCoarsestCholesky =
        factorCoarsestTangentBlockLevel(buildScratchInOut.doubleCoarseLevels.front(),
                                        buildScratchInOut.coarsestLowerTriangle, hierarchyInOut.coarsestCholesky);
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
