#include "column-fracture/fn/RigidPlateMultigridInternal.hpp"

#include "scratch-memory/service/ThreadLocalScratchRegistry.hpp"
#include "spherical-multigrid/fn/DenseCholeskySolver.hpp"

#include "work-queue/service/WorkQueue.hpp"
#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnFracture::detail {
namespace {

struct CoarseBlockEntry {
    std::uint32_t neighborAggregate = 0U;
    SymmetricBlock3x3Double block{};
};

} // namespace

bool coarsenRigidPlateLevel(RigidPlateMultigridLevel& fineLevel, std::uint32_t coarseAggregateCount,
                            RigidPlateMultigridLevel& coarseLevelOut) {
    coarseLevelOut.aggregateCount = coarseAggregateCount;
    coarseLevelOut.diagonalBlocks.assign(coarseAggregateCount, SymmetricBlock3x3Double{});
    coarseLevelOut.inverseDiagonalBlocks.resize(coarseAggregateCount);
    coarseLevelOut.rowOffsets.assign(static_cast<std::size_t>(coarseAggregateCount) + 1U, 0U);
    coarseLevelOut.upperTriangleOffsets.assign(coarseAggregateCount, 0U);
    coarseLevelOut.neighborAggregates.clear();
    coarseLevelOut.offDiagonalBlocks.clear();
    coarseLevelOut.parentAggregateByChild.clear();
    coarseLevelOut.childOffsetsByParent.clear();
    coarseLevelOut.childIndicesByParent.clear();
    coarseLevelOut.fineOffDiagonalToCoarseSlot.clear();
    coarseLevelOut.neighborAggregates.reserve(static_cast<std::size_t>(coarseAggregateCount) * 8U);
    coarseLevelOut.offDiagonalBlocks.reserve(static_cast<std::size_t>(coarseAggregateCount) * 8U);
    fineLevel.fineOffDiagonalToCoarseSlot.assign(fineLevel.offDiagonalBlocks.size(), rigidPlateCoarseSentinelSlot);

    thread_local scratchMemory::ManagedThreadLocalScratch<std::vector<CoarseBlockEntry>> localRowScratch{};
    auto& localRow = localRowScratch.get();
    localRow.reserve(32U);
    for (std::uint32_t coarseNode = 0U; coarseNode < coarseAggregateCount; ++coarseNode) {
        SymmetricBlock3x3Double diagonal{};
        localRow.clear();
        const std::uint32_t childBegin = fineLevel.childOffsetsByParent[coarseNode];
        const std::uint32_t childEnd = fineLevel.childOffsetsByParent[static_cast<std::size_t>(coarseNode) + 1U];
        for (std::uint32_t childSlot = childBegin; childSlot < childEnd; ++childSlot) {
            const std::uint32_t fineNode = fineLevel.childIndicesByParent[childSlot];
            accumulateBlock3x3(diagonal, fineLevel.diagonalBlocks[fineNode]);
            const std::uint32_t rowBegin = fineLevel.rowOffsets[fineNode];
            const std::uint32_t rowEnd = fineLevel.rowOffsets[static_cast<std::size_t>(fineNode) + 1U];
            for (std::uint32_t fineSlot = rowBegin; fineSlot < rowEnd; ++fineSlot) {
                const std::uint32_t parentNeighbor =
                    fineLevel.parentAggregateByChild[fineLevel.neighborAggregates[fineSlot]];
                if (parentNeighbor == coarseNode) {
                    accumulateBlock3x3(diagonal, fineLevel.offDiagonalBlocks[fineSlot]);
                    continue;
                }
                bool merged = false;
                for (auto& existing : localRow) {
                    if (existing.neighborAggregate == parentNeighbor) {
                        accumulateBlock3x3(existing.block, fineLevel.offDiagonalBlocks[fineSlot]);
                        merged = true;
                        break;
                    }
                }
                if (!merged) {
                    localRow.push_back(CoarseBlockEntry{
                        .neighborAggregate = parentNeighbor,
                        .block = fineLevel.offDiagonalBlocks[fineSlot],
                    });
                }
            }
        }
        if (!finalizeDiagonalBlock3x3(diagonal, coarseLevelOut.inverseDiagonalBlocks[coarseNode])) {
            return false;
        }
        coarseLevelOut.diagonalBlocks[coarseNode] = diagonal;
        std::ranges::sort(localRow, {}, &CoarseBlockEntry::neighborAggregate);
        const std::uint32_t coarseBegin = static_cast<std::uint32_t>(coarseLevelOut.neighborAggregates.size());
        std::uint32_t upperOffset = coarseBegin + static_cast<std::uint32_t>(localRow.size());
        bool foundUpper = false;
        for (const auto& entry : localRow) {
            if (!foundUpper && entry.neighborAggregate > coarseNode) {
                upperOffset = static_cast<std::uint32_t>(coarseLevelOut.neighborAggregates.size());
                foundUpper = true;
            }
            coarseLevelOut.neighborAggregates.push_back(entry.neighborAggregate);
            coarseLevelOut.offDiagonalBlocks.push_back(entry.block);
        }
        const std::uint32_t coarseEnd = static_cast<std::uint32_t>(coarseLevelOut.neighborAggregates.size());
        coarseLevelOut.rowOffsets[static_cast<std::size_t>(coarseNode) + 1U] = coarseEnd;
        coarseLevelOut.upperTriangleOffsets[coarseNode] = upperOffset;

        for (std::uint32_t childSlot = childBegin; childSlot < childEnd; ++childSlot) {
            const std::uint32_t fineNode = fineLevel.childIndicesByParent[childSlot];
            const std::uint32_t fineBegin = fineLevel.rowOffsets[fineNode];
            const std::uint32_t fineEnd = fineLevel.rowOffsets[static_cast<std::size_t>(fineNode) + 1U];
            for (std::uint32_t fineSlot = fineBegin; fineSlot < fineEnd; ++fineSlot) {
                const std::uint32_t parentNeighbor =
                    fineLevel.parentAggregateByChild[fineLevel.neighborAggregates[fineSlot]];
                if (parentNeighbor == coarseNode) {
                    continue;
                }
                for (std::uint32_t coarseSlot = coarseBegin; coarseSlot < coarseEnd; ++coarseSlot) {
                    if (coarseLevelOut.neighborAggregates[coarseSlot] == parentNeighbor) {
                        fineLevel.fineOffDiagonalToCoarseSlot[fineSlot] = coarseSlot;
                        break;
                    }
                }
            }
        }
    }
    return true;
}

bool refreshCoarseRigidPlateLevels(RigidPlateMultigridHierarchy& hierarchyInOut, core::WorkQueue* workQueue) {
    for (std::size_t levelIndex = 0U; levelIndex + 1U < hierarchyInOut.coarseLevels.size(); ++levelIndex) {
        const RigidPlateMultigridLevel& fineLevel = hierarchyInOut.coarseLevels[levelIndex];
        RigidPlateMultigridLevel& coarseLevel = hierarchyInOut.coarseLevels[levelIndex + 1U];
        const std::uint32_t coarseCount = coarseLevel.aggregateCount;
        std::atomic<bool> hasCoarseFailure{false};
        const auto refreshCoarseRange = [&](std::uint32_t beginCoarse, std::uint32_t endCoarse) noexcept {
            for (std::uint32_t coarseNode = beginCoarse; coarseNode < endCoarse; ++coarseNode) {
                const std::uint32_t coarseRowBegin = coarseLevel.rowOffsets[coarseNode];
                const std::uint32_t coarseRowEnd = coarseLevel.rowOffsets[static_cast<std::size_t>(coarseNode) + 1U];
                for (std::uint32_t slot = coarseRowBegin; slot < coarseRowEnd; ++slot) {
                    coarseLevel.offDiagonalBlocks[slot] = SymmetricBlock3x3Double{};
                }
                SymmetricBlock3x3Double diagonal{};
                const std::uint32_t childBegin = fineLevel.childOffsetsByParent[coarseNode];
                const std::uint32_t childEnd =
                    fineLevel.childOffsetsByParent[static_cast<std::size_t>(coarseNode) + 1U];
                for (std::uint32_t childSlot = childBegin; childSlot < childEnd; ++childSlot) {
                    const std::uint32_t fineNode = fineLevel.childIndicesByParent[childSlot];
                    accumulateBlock3x3(diagonal, fineLevel.diagonalBlocks[fineNode]);
                    const std::uint32_t fineRowBegin = fineLevel.rowOffsets[fineNode];
                    const std::uint32_t fineRowEnd = fineLevel.rowOffsets[static_cast<std::size_t>(fineNode) + 1U];
                    for (std::uint32_t fineSlot = fineRowBegin; fineSlot < fineRowEnd; ++fineSlot) {
                        const std::uint32_t mappedSlot = fineLevel.fineOffDiagonalToCoarseSlot[fineSlot];
                        if (mappedSlot == rigidPlateCoarseSentinelSlot) {
                            accumulateBlock3x3(diagonal, fineLevel.offDiagonalBlocks[fineSlot]);
                        } else {
                            accumulateBlock3x3(coarseLevel.offDiagonalBlocks[mappedSlot],
                                               fineLevel.offDiagonalBlocks[fineSlot]);
                        }
                    }
                }
                if (!finalizeDiagonalBlock3x3(diagonal, coarseLevel.inverseDiagonalBlocks[coarseNode])) {
                    hasCoarseFailure.store(true, std::memory_order_relaxed);
                    return;
                }
                coarseLevel.diagonalBlocks[coarseNode] = diagonal;
            }
        };
        if (workQueue != nullptr && fineLevel.aggregateCount >= rigidPlateFirstLevelAssemblyThreshold &&
            coarseCount >= rigidPlateCoarseRestrictParallelParentThreshold) {
            const std::size_t chunkSize = rigidPlateCoarseRestrictParallelChunkSize;
            const std::size_t chunkCount = (static_cast<std::size_t>(coarseCount) + chunkSize - 1U) / chunkSize;
            workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
                const std::uint32_t beginCoarse = static_cast<std::uint32_t>(chunkIndex * chunkSize);
                const std::uint32_t endCoarse = static_cast<std::uint32_t>(
                    std::min<std::size_t>(static_cast<std::size_t>(beginCoarse) + chunkSize, coarseCount));
                refreshCoarseRange(beginCoarse, endCoarse);
            });
        } else {
            refreshCoarseRange(0U, coarseCount);
        }
        if (hasCoarseFailure.load(std::memory_order_relaxed)) {
            hierarchyInOut.isValid = false;
            return false;
        }
    }
    return true;
}

void finalizeRigidPlateCoarsestFactorAndWorkspace(RigidPlateMultigridHierarchy& hierarchyInOut,
                                                  RigidPlateMultigridWorkspace& workspaceInOut) {
    const RigidPlateMultigridLevel& coarsestLevel = hierarchyInOut.coarseLevels.back();
    const std::size_t scalarDimension = static_cast<std::size_t>(coarsestLevel.aggregateCount) * 3U;
    hierarchyInOut.hasCoarsestCholesky = false;
    if (scalarDimension > 0U && scalarDimension <= rigidPlateCoarsestDirectDimensionLimit) {
        auto& lowerTriangle = workspaceInOut.coarsestLowerTriangleScratch;
        lowerTriangle.assign((scalarDimension * (scalarDimension + 1U)) / 2U, 0.0);
        const auto setLowerEntry = [&](std::size_t row, std::size_t column, double value) noexcept {
            if (column <= row) {
                lowerTriangle[(row * (row + 1U)) / 2U + column] = value;
            }
        };
        for (std::uint32_t aggregateIndex = 0U; aggregateIndex < coarsestLevel.aggregateCount; ++aggregateIndex) {
            const std::size_t baseRow = static_cast<std::size_t>(aggregateIndex) * 3U;
            const auto& diagonal = coarsestLevel.diagonalBlocks[aggregateIndex];
            for (std::size_t row = 0U; row < 3U; ++row) {
                for (std::size_t column = 0U; column <= row; ++column) {
                    setLowerEntry(baseRow + row, baseRow + column, diagonal[row * 3U + column]);
                }
            }
            const std::uint32_t rowBegin = coarsestLevel.rowOffsets[aggregateIndex];
            const std::uint32_t rowEnd = coarsestLevel.rowOffsets[static_cast<std::size_t>(aggregateIndex) + 1U];
            for (std::uint32_t slot = rowBegin; slot < rowEnd; ++slot) {
                const std::uint32_t neighborAggregate = coarsestLevel.neighborAggregates[slot];
                if (neighborAggregate >= aggregateIndex) {
                    continue;
                }
                const std::size_t baseColumn = static_cast<std::size_t>(neighborAggregate) * 3U;
                const auto& block = coarsestLevel.offDiagonalBlocks[slot];
                for (std::size_t row = 0U; row < 3U; ++row) {
                    for (std::size_t column = 0U; column < 3U; ++column) {
                        setLowerEntry(baseRow + row, baseColumn + column, block[row * 3U + column]);
                    }
                }
            }
        }
        hierarchyInOut.hasCoarsestCholesky = sphericalMultigrid::factorDenseSymmetricPositiveDefinite(
            scalarDimension, lowerTriangle, hierarchyInOut.coarsestCholesky);
    }

    workspaceInOut.fineSmoothedSolution.resize(hierarchyInOut.fineCellCount);
    const std::size_t levelCount = hierarchyInOut.coarseLevels.size();
    workspaceInOut.levelRightHandSides.resize(levelCount);
    workspaceInOut.levelSolutions.resize(levelCount);
    workspaceInOut.levelSmootherScratch.resize(levelCount);
    workspaceInOut.levelKrylovPrimaryDirection.resize(levelCount);
    workspaceInOut.levelKrylovPrimaryAction.resize(levelCount);
    workspaceInOut.levelKrylovResidual.resize(levelCount);
    workspaceInOut.levelKrylovSecondaryDirection.resize(levelCount);
    workspaceInOut.levelKrylovSecondaryAction.resize(levelCount);
    for (std::size_t levelIndex = 0U; levelIndex < levelCount; ++levelIndex) {
        const std::size_t levelDimension =
            static_cast<std::size_t>(hierarchyInOut.coarseLevels[levelIndex].aggregateCount) * 3U;
        workspaceInOut.levelRightHandSides[levelIndex].resize(levelDimension);
        workspaceInOut.levelSolutions[levelIndex].resize(levelDimension);
        workspaceInOut.levelSmootherScratch[levelIndex].resize(levelDimension);
        workspaceInOut.levelKrylovPrimaryDirection[levelIndex].resize(levelDimension);
        workspaceInOut.levelKrylovPrimaryAction[levelIndex].resize(levelDimension);
        workspaceInOut.levelKrylovResidual[levelIndex].resize(levelDimension);
        workspaceInOut.levelKrylovSecondaryDirection[levelIndex].resize(levelDimension);
        workspaceInOut.levelKrylovSecondaryAction[levelIndex].resize(levelDimension);
    }
}

} // namespace derivean::simulation::columnFracture::detail
