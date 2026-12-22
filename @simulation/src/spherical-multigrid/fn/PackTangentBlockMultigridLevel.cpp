#include "spherical-multigrid/fn/PackTangentBlockMultigridLevel.hpp"

#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::sphericalMultigrid::detail {
namespace {

[[nodiscard]] Block2x2Float scaleBlockToFloat(const Block2x2& block, double scaleFactor) noexcept {
    return Block2x2Float{
        static_cast<float>(block[0] * scaleFactor),
        static_cast<float>(block[1] * scaleFactor),
        static_cast<float>(block[2] * scaleFactor),
        static_cast<float>(block[3] * scaleFactor),
    };
}

} // namespace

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

bool factorCoarsestTangentBlockLevel(const TangentBlockMultigridLevel& coarsestLevel,
                                     std::vector<double>& lowerTriangleScratch, DenseCholeskyFactor& factorOut) {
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

} // namespace derivean::simulation::sphericalMultigrid::detail
