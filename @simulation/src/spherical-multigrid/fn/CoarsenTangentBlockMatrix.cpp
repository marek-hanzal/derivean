#include "spherical-multigrid/fn/CoarsenTangentBlockMatrix.hpp"

#include "spherical-multigrid/fn/TangentBlockCoarsenInternal.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>
#include <vector>

namespace derivean::simulation::sphericalMultigrid {
namespace {

struct NeighborBlockEntry {
    std::uint32_t neighborCell = 0U;
    Block2x2 block{};
};

struct CoarsenedRowChunk {
    std::vector<std::uint32_t> rowNeighborCounts;
    std::vector<std::uint32_t> neighborCells;
    std::vector<Block2x2> offDiagonalBlocks;
};

} // namespace

bool invertSymmetricPositiveDefinite2x2(const Block2x2& block, Block2x2& inverseOut) noexcept {
    const double diagonal00 = block[0];
    const double offDiagonal = 0.5 * (block[1] + block[2]);
    const double diagonal11 = block[3];
    const double determinant = diagonal00 * diagonal11 - offDiagonal * offDiagonal;
    if (!(diagonal00 > 0.0) || !(diagonal11 > 0.0) || !(determinant > 0.0) || !std::isfinite(determinant)) {
        return false;
    }
    const double inverseDeterminant = 1.0 / determinant;
    inverseOut = {
        diagonal11 * inverseDeterminant,
        -offDiagonal * inverseDeterminant,
        -offDiagonal * inverseDeterminant,
        diagonal00 * inverseDeterminant,
    };
    return true;
}

std::expected<TangentBlockMultigridLevel, std::string> coarsenTangentBlockLevel(
    const TangentBlockMatrixView& fineMatrix, const SphericalHierarchyTransfer& transfer, core::WorkQueue* workQueue) {
    const std::uint32_t coarseCellCount = transfer.coarseCellCount;
    const auto& childOffsets = transfer.fineChildrenOffsetsByCoarseCell;
    const auto& fineChildren = transfer.fineChildrenByCoarseCell;

    TangentBlockMultigridLevel coarseLevel{};
    coarseLevel.cellCount = coarseCellCount;
    coarseLevel.diagonalBlocks.resize(coarseCellCount);
    coarseLevel.inverseDiagonalBlocks.resize(coarseCellCount);
    coarseLevel.rowOffsets.resize(static_cast<std::size_t>(coarseCellCount) + 1U, 0U);

    const std::uint32_t chunkSize = detail::computeCoarsenChunkSize(coarseCellCount);
    const std::size_t chunkCount = (static_cast<std::size_t>(coarseCellCount) + chunkSize - 1U) / chunkSize;
    std::vector<CoarsenedRowChunk> chunks(chunkCount);
    std::atomic<std::uint32_t> firstFailedCell{coarseCellCount};

    const auto buildChunk = [&](std::size_t chunkIndex) {
        const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * chunkSize);
        const std::uint32_t endCell =
            static_cast<std::uint32_t>(std::min<std::size_t>(beginCell + chunkSize, coarseCellCount));
        auto& chunk = chunks[chunkIndex];
        chunk.rowNeighborCounts.resize(endCell - beginCell, 0U);
        chunk.neighborCells.reserve(static_cast<std::size_t>(endCell - beginCell) * 8U);
        chunk.offDiagonalBlocks.reserve(static_cast<std::size_t>(endCell - beginCell) * 8U);

        std::vector<NeighborBlockEntry> rowBuffer;
        rowBuffer.reserve(24U);
        for (std::uint32_t coarseCell = beginCell; coarseCell < endCell; ++coarseCell) {
            rowBuffer.clear();
            Block2x2 diagonalAccumulator{};
            const std::uint32_t childBegin = childOffsets[coarseCell];
            const std::uint32_t childEnd = childOffsets[static_cast<std::size_t>(coarseCell) + 1U];

            for (std::uint32_t childSlot = childBegin; childSlot < childEnd; ++childSlot) {
                const std::uint32_t fineCell = fineChildren[childSlot];
                const Block2x2& rotationLeft = transfer.coarseToFineTangentRotations[fineCell];
                const Block2x2 rotatedDiagonal = detail::multiplyBlocks(
                    detail::multiplyTransposeLeftBlock(rotationLeft, fineMatrix.diagonalBlocks[fineCell]),
                    rotationLeft);
                detail::accumulateBlock(diagonalAccumulator, rotatedDiagonal);

                const std::size_t rowBegin = fineMatrix.rowOffsets[fineCell];
                const std::size_t rowEnd = fineMatrix.rowOffsets[static_cast<std::size_t>(fineCell) + 1U];
                for (std::size_t entry = rowBegin; entry < rowEnd; ++entry) {
                    const std::uint32_t fineNeighbor = fineMatrix.neighborCells[entry];
                    const std::uint32_t coarseNeighbor = transfer.parentCoarseCellByFineCell[fineNeighbor];
                    const Block2x2& rotationRight = transfer.coarseToFineTangentRotations[fineNeighbor];
                    const Block2x2 rotatedOffDiagonal = detail::multiplyBlocks(
                        detail::multiplyTransposeLeftBlock(rotationLeft, fineMatrix.offDiagonalBlocks[entry]),
                        rotationRight);
                    if (coarseNeighbor == coarseCell) {
                        detail::accumulateBlock(diagonalAccumulator, rotatedOffDiagonal);
                        continue;
                    }
                    bool merged = false;
                    for (auto& existing : rowBuffer) {
                        if (existing.neighborCell == coarseNeighbor) {
                            detail::accumulateBlock(existing.block, rotatedOffDiagonal);
                            merged = true;
                            break;
                        }
                    }
                    if (!merged) {
                        rowBuffer.push_back({coarseNeighbor, rotatedOffDiagonal});
                    }
                }
            }

            const double symmetricOffDiagonal = 0.5 * (diagonalAccumulator[1] + diagonalAccumulator[2]);
            diagonalAccumulator[1] = symmetricOffDiagonal;
            diagonalAccumulator[2] = symmetricOffDiagonal;
            coarseLevel.diagonalBlocks[coarseCell] = diagonalAccumulator;
            if (!invertSymmetricPositiveDefinite2x2(diagonalAccumulator,
                                                    coarseLevel.inverseDiagonalBlocks[coarseCell])) {
                std::uint32_t expected = firstFailedCell.load(std::memory_order_relaxed);
                while (coarseCell < expected &&
                       !firstFailedCell.compare_exchange_weak(expected, coarseCell, std::memory_order_relaxed)) {
                }
                return;
            }

            std::ranges::sort(rowBuffer, {}, &NeighborBlockEntry::neighborCell);
            chunk.rowNeighborCounts[coarseCell - beginCell] = static_cast<std::uint32_t>(rowBuffer.size());
            for (const auto& entry : rowBuffer) {
                chunk.neighborCells.push_back(entry.neighborCell);
                chunk.offDiagonalBlocks.push_back(entry.block);
            }
        }
    };

    if (workQueue != nullptr && coarseCellCount >= detail::parallelCoarsenThreshold && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, buildChunk);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            buildChunk(chunkIndex);
        }
    }

    if (const std::uint32_t failed = firstFailedCell.load(std::memory_order_relaxed); failed < coarseCellCount) {
        return std::unexpected(
            std::format("Tangent block multigrid coarsening encountered non-SPD diagonal at cell {}", failed));
    }

    std::size_t totalEntries = 0U;
    std::vector<std::size_t> chunkWriteOffsets(chunkCount, 0U);
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        chunkWriteOffsets[chunkIndex] = totalEntries;
        const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * chunkSize);
        const auto& counts = chunks[chunkIndex].rowNeighborCounts;
        for (std::size_t localIndex = 0U; localIndex < counts.size(); ++localIndex) {
            coarseLevel.rowOffsets[beginCell + localIndex] = totalEntries;
            totalEntries += counts[localIndex];
        }
    }
    coarseLevel.rowOffsets[coarseCellCount] = totalEntries;
    coarseLevel.neighborCells.resize(totalEntries);
    coarseLevel.offDiagonalBlocks.resize(totalEntries);

    const auto copyChunk = [&](std::size_t chunkIndex) noexcept {
        const auto& chunk = chunks[chunkIndex];
        std::copy(chunk.neighborCells.begin(), chunk.neighborCells.end(),
                  coarseLevel.neighborCells.begin() + static_cast<std::ptrdiff_t>(chunkWriteOffsets[chunkIndex]));
        std::copy(chunk.offDiagonalBlocks.begin(), chunk.offDiagonalBlocks.end(),
                  coarseLevel.offDiagonalBlocks.begin() + static_cast<std::ptrdiff_t>(chunkWriteOffsets[chunkIndex]));
    };
    if (workQueue != nullptr && coarseCellCount >= detail::parallelCoarsenThreshold && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, copyChunk);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            copyChunk(chunkIndex);
        }
    }
    return coarseLevel;
}

} // namespace derivean::simulation::sphericalMultigrid
