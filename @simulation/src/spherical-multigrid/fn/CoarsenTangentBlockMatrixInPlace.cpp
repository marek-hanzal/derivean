#include "spherical-multigrid/fn/CoarsenTangentBlockMatrix.hpp"

#include "spherical-multigrid/fn/TangentBlockCoarsenInternal.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <format>
#include <utility>
#include <vector>

namespace derivean::simulation::sphericalMultigrid {
namespace {

void populateFineSlotToCoarseEntryMap(const TangentBlockMatrixView& fineMatrix,
                                      const SphericalHierarchyTransfer& transfer,
                                      const TangentBlockMultigridLevel& coarseLevel,
                                      std::vector<std::uint32_t>& fineSlotToCoarseEntryOut,
                                      core::WorkQueue* workQueue) {
    const std::uint32_t coarseCellCount = transfer.coarseCellCount;
    fineSlotToCoarseEntryOut.resize(fineMatrix.offDiagonalBlocks.size(), detail::coarseDiagonalSlotSentinel);
    const std::uint32_t chunkSize = detail::computeCoarsenChunkSize(coarseCellCount);
    const std::size_t chunkCount = (static_cast<std::size_t>(coarseCellCount) + chunkSize - 1U) / chunkSize;

    const auto& childOffsets = transfer.fineChildrenOffsetsByCoarseCell;
    const auto& fineChildren = transfer.fineChildrenByCoarseCell;
    const auto& parentCoarseCell = transfer.parentCoarseCellByFineCell;
    auto* slotMapData = fineSlotToCoarseEntryOut.data();

    const auto mapChunk = [&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * chunkSize);
        const std::uint32_t endCell =
            static_cast<std::uint32_t>(std::min<std::size_t>(beginCell + chunkSize, coarseCellCount));
        for (std::uint32_t coarseCell = beginCell; coarseCell < endCell; ++coarseCell) {
            const std::size_t coarseRowBegin = coarseLevel.rowOffsets[coarseCell];
            const std::size_t coarseRowEnd = coarseLevel.rowOffsets[static_cast<std::size_t>(coarseCell) + 1U];
            const std::uint32_t childBegin = childOffsets[coarseCell];
            const std::uint32_t childEnd = childOffsets[static_cast<std::size_t>(coarseCell) + 1U];
            for (std::uint32_t childSlot = childBegin; childSlot < childEnd; ++childSlot) {
                const std::uint32_t fineCell = fineChildren[childSlot];
                const std::size_t fineRowBegin = fineMatrix.rowOffsets[fineCell];
                const std::size_t fineRowEnd = fineMatrix.rowOffsets[static_cast<std::size_t>(fineCell) + 1U];
                for (std::size_t entry = fineRowBegin; entry < fineRowEnd; ++entry) {
                    const std::uint32_t coarseNeighbor = parentCoarseCell[fineMatrix.neighborCells[entry]];
                    if (coarseNeighbor == coarseCell) {
                        slotMapData[entry] = detail::coarseDiagonalSlotSentinel;
                        continue;
                    }
                    std::uint32_t mappedSlot = detail::coarseDiagonalSlotSentinel;
                    for (std::size_t coarseSlot = coarseRowBegin; coarseSlot < coarseRowEnd; ++coarseSlot) {
                        if (coarseLevel.neighborCells[coarseSlot] == coarseNeighbor) {
                            mappedSlot = static_cast<std::uint32_t>(coarseSlot);
                            break;
                        }
                    }
                    slotMapData[entry] = mappedSlot;
                }
            }
        }
    };

    if (workQueue != nullptr && coarseCellCount >= detail::parallelCoarsenThreshold && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, mapChunk);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            mapChunk(chunkIndex);
        }
    }
}

} // namespace

std::expected<void, std::string> coarsenTangentBlockLevelInPlace(const TangentBlockMatrixView& fineMatrix,
                                                                 const SphericalHierarchyTransfer& transfer,
                                                                 TangentBlockMultigridLevel& coarseLevelInOut,
                                                                 std::vector<std::uint32_t>& fineSlotToCoarseEntryInOut,
                                                                 core::WorkQueue* workQueue) {
    const std::uint32_t coarseCellCount = transfer.coarseCellCount;
    const bool hasCachedTopology =
        coarseLevelInOut.cellCount == coarseCellCount && coarseLevelInOut.diagonalBlocks.size() == coarseCellCount &&
        coarseLevelInOut.inverseDiagonalBlocks.size() == coarseCellCount &&
        coarseLevelInOut.rowOffsets.size() == static_cast<std::size_t>(coarseCellCount) + 1U &&
        coarseLevelInOut.offDiagonalBlocks.size() == coarseLevelInOut.neighborCells.size() &&
        fineSlotToCoarseEntryInOut.size() == fineMatrix.offDiagonalBlocks.size();

    if (!hasCachedTopology) {
        auto builtCoarse = coarsenTangentBlockLevel(fineMatrix, transfer, workQueue);
        if (!builtCoarse) {
            return std::unexpected(std::move(builtCoarse.error()));
        }
        coarseLevelInOut = std::move(*builtCoarse);
        populateFineSlotToCoarseEntryMap(fineMatrix, transfer, coarseLevelInOut, fineSlotToCoarseEntryInOut, workQueue);
        return {};
    }

    const auto* childOffsets = transfer.fineChildrenOffsetsByCoarseCell.data();
    const auto* fineChildren = transfer.fineChildrenByCoarseCell.data();
    const auto* rotations = transfer.coarseToFineTangentRotations.data();
    const auto* fineDiagonals = fineMatrix.diagonalBlocks.data();
    const auto* fineRowOffsets = fineMatrix.rowOffsets.data();
    const auto* fineNeighbors = fineMatrix.neighborCells.data();
    const auto* fineOffDiagonals = fineMatrix.offDiagonalBlocks.data();
    const auto* slotMap = fineSlotToCoarseEntryInOut.data();
    const auto* coarseRowOffsets = coarseLevelInOut.rowOffsets.data();
    auto* coarseDiagonals = coarseLevelInOut.diagonalBlocks.data();
    auto* coarseInverseDiagonals = coarseLevelInOut.inverseDiagonalBlocks.data();
    auto* coarseOffDiagonals = coarseLevelInOut.offDiagonalBlocks.data();

    const std::uint32_t chunkSize = detail::computeCoarsenChunkSize(coarseCellCount);
    const std::size_t chunkCount = (static_cast<std::size_t>(coarseCellCount) + chunkSize - 1U) / chunkSize;
    std::atomic<std::uint32_t> firstFailedCell{coarseCellCount};

    const auto updateChunk = [&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * chunkSize);
        const std::uint32_t endCell =
            static_cast<std::uint32_t>(std::min<std::size_t>(beginCell + chunkSize, coarseCellCount));
        for (std::uint32_t coarseCell = beginCell; coarseCell < endCell; ++coarseCell) {
            const std::size_t coarseRowBegin = coarseRowOffsets[coarseCell];
            const std::size_t coarseRowEnd = coarseRowOffsets[static_cast<std::size_t>(coarseCell) + 1U];
            for (std::size_t slot = coarseRowBegin; slot < coarseRowEnd; ++slot) {
                coarseOffDiagonals[slot] = Block2x2{};
            }

            Block2x2 diagonalAccumulator{};
            const std::uint32_t childBegin = childOffsets[coarseCell];
            const std::uint32_t childEnd = childOffsets[static_cast<std::size_t>(coarseCell) + 1U];
            for (std::uint32_t childSlot = childBegin; childSlot < childEnd; ++childSlot) {
                const std::uint32_t fineCell = fineChildren[childSlot];
                const Block2x2& rotationLeft = rotations[fineCell];
                const Block2x2 rotatedDiagonal = detail::multiplyBlocks(
                    detail::multiplyTransposeLeftBlock(rotationLeft, fineDiagonals[fineCell]), rotationLeft);
                detail::accumulateBlock(diagonalAccumulator, rotatedDiagonal);

                const std::size_t fineRowBegin = fineRowOffsets[fineCell];
                const std::size_t fineRowEnd = fineRowOffsets[static_cast<std::size_t>(fineCell) + 1U];
                for (std::size_t entry = fineRowBegin; entry < fineRowEnd; ++entry) {
                    const Block2x2& rotationRight = rotations[fineNeighbors[entry]];
                    const Block2x2 rotatedOffDiagonal = detail::multiplyBlocks(
                        detail::multiplyTransposeLeftBlock(rotationLeft, fineOffDiagonals[entry]), rotationRight);
                    const std::uint32_t targetSlot = slotMap[entry];
                    if (targetSlot == detail::coarseDiagonalSlotSentinel) {
                        detail::accumulateBlock(diagonalAccumulator, rotatedOffDiagonal);
                    } else {
                        detail::accumulateBlock(coarseOffDiagonals[targetSlot], rotatedOffDiagonal);
                    }
                }
            }

            const double symmetricOffDiagonal = 0.5 * (diagonalAccumulator[1] + diagonalAccumulator[2]);
            diagonalAccumulator[1] = symmetricOffDiagonal;
            diagonalAccumulator[2] = symmetricOffDiagonal;
            coarseDiagonals[coarseCell] = diagonalAccumulator;
            if (!invertSymmetricPositiveDefinite2x2(diagonalAccumulator, coarseInverseDiagonals[coarseCell])) {
                std::uint32_t expected = firstFailedCell.load(std::memory_order_relaxed);
                while (coarseCell < expected &&
                       !firstFailedCell.compare_exchange_weak(expected, coarseCell, std::memory_order_relaxed)) {
                }
                return;
            }
        }
    };

    if (workQueue != nullptr && coarseCellCount >= detail::parallelCoarsenThreshold && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, updateChunk);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            updateChunk(chunkIndex);
        }
    }

    if (const std::uint32_t failed = firstFailedCell.load(std::memory_order_relaxed); failed < coarseCellCount) {
        return std::unexpected(
            std::format("Tangent block multigrid coarsening encountered non-SPD diagonal at cell {}", failed));
    }
    return {};
}

} // namespace derivean::simulation::sphericalMultigrid
