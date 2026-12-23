#include "column-fracture/fn/RigidPlateMultigrid.hpp"

#include "column-fracture/fn/AggregateRigidPlateLevel.hpp"
#include "column-fracture/fn/RigidPlateMultigridInternal.hpp"

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace derivean::simulation::columnFracture {
namespace {

struct CoarseBlockEntry {
    std::uint32_t neighborAggregate = 0U;
    SymmetricBlock3x3Double block{};
};

void packSortedBlockRows(std::uint32_t aggregateCount, std::vector<std::vector<CoarseBlockEntry>>& rowEntries,
                         RigidPlateMultigridLevel& levelOut) {
    levelOut.rowOffsets.resize(static_cast<std::size_t>(aggregateCount) + 1U, 0U);
    for (std::uint32_t aggregateIndex = 0U; aggregateIndex < aggregateCount; ++aggregateIndex) {
        levelOut.rowOffsets[static_cast<std::size_t>(aggregateIndex) + 1U] =
            levelOut.rowOffsets[aggregateIndex] + static_cast<std::uint32_t>(rowEntries[aggregateIndex].size());
    }
    const std::uint32_t totalEntries = levelOut.rowOffsets.back();
    levelOut.neighborAggregates.resize(totalEntries);
    levelOut.offDiagonalBlocks.resize(totalEntries);
    for (std::uint32_t aggregateIndex = 0U; aggregateIndex < aggregateCount; ++aggregateIndex) {
        std::uint32_t writeCursor = levelOut.rowOffsets[aggregateIndex];
        for (const auto& entry : rowEntries[aggregateIndex]) {
            levelOut.neighborAggregates[writeCursor] = entry.neighborAggregate;
            levelOut.offDiagonalBlocks[writeCursor] = entry.block;
            ++writeCursor;
        }
    }
}

[[nodiscard]] bool assembleFirstLevelGalerkin(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                              std::span<const double> cellBasalStiffnessNewtonsPerMeter,
                                              std::span<const double> edgeSpringStiffnessNewtonsPerMeter,
                                              const RigidPlateMultigridHierarchy& hierarchy,
                                              std::uint32_t firstLevelCount, RigidPlateMultigridLevel& firstLevelOut,
                                              core::WorkQueue* workQueue) {
    firstLevelOut = RigidPlateMultigridLevel{};
    firstLevelOut.aggregateCount = firstLevelCount;
    firstLevelOut.diagonalBlocks.assign(firstLevelCount, SymmetricBlock3x3Double{});
    firstLevelOut.inverseDiagonalBlocks.resize(firstLevelCount);

    std::vector<std::vector<CoarseBlockEntry>> rowEntries(firstLevelCount);
    std::atomic<bool> hasSingularDiagonal{false};
    detail::dispatchAggregateChunks(
        firstLevelCount, detail::rigidPlateFirstLevelAssemblyThreshold, workQueue,
        [&](std::uint32_t beginAggregate, std::uint32_t endAggregate) {
            for (std::uint32_t aggregateIndex = beginAggregate; aggregateIndex < endAggregate; ++aggregateIndex) {
                SymmetricBlock3x3Double diagonal{};
                auto& row = rowEntries[aggregateIndex];
                row.reserve(10U);
                detail::accumulateFirstLevelAggregateGalerkin(
                    grid, cellBasalStiffnessNewtonsPerMeter, edgeSpringStiffnessNewtonsPerMeter, hierarchy,
                    aggregateIndex, diagonal,
                    [&](std::uint32_t neighborAggregate, const core::Vector3Double& selfLever,
                        const core::Vector3Double& neighborLever, double stiffness) {
                        for (auto& existing : row) {
                            if (existing.neighborAggregate == neighborAggregate) {
                                detail::accumulateOuterProduct3x3(existing.block, selfLever, neighborLever, stiffness);
                                return;
                            }
                        }
                        SymmetricBlock3x3Double offDiagonalBlock{};
                        detail::accumulateOuterProduct3x3(offDiagonalBlock, selfLever, neighborLever, stiffness);
                        row.push_back(
                            CoarseBlockEntry{.neighborAggregate = neighborAggregate, .block = offDiagonalBlock});
                    });
                if (!detail::finalizeDiagonalBlock3x3(diagonal, firstLevelOut.inverseDiagonalBlocks[aggregateIndex])) {
                    hasSingularDiagonal.store(true, std::memory_order_relaxed);
                    return;
                }
                firstLevelOut.diagonalBlocks[aggregateIndex] = diagonal;
                std::ranges::sort(row, {}, &CoarseBlockEntry::neighborAggregate);
            }
        });
    if (hasSingularDiagonal.load(std::memory_order_relaxed)) {
        return false;
    }
    packSortedBlockRows(firstLevelCount, rowEntries, firstLevelOut);
    return true;
}

[[nodiscard]] bool coarsenRigidPlateLevel(RigidPlateMultigridLevel& fineLevel, std::uint32_t coarseAggregateCount,
                                          RigidPlateMultigridLevel& coarseLevelOut) {
    coarseLevelOut = RigidPlateMultigridLevel{};
    coarseLevelOut.aggregateCount = coarseAggregateCount;
    coarseLevelOut.diagonalBlocks.assign(coarseAggregateCount, SymmetricBlock3x3Double{});
    coarseLevelOut.inverseDiagonalBlocks.resize(coarseAggregateCount);

    std::vector<std::vector<CoarseBlockEntry>> rowEntries(coarseAggregateCount);
    for (std::uint32_t fineNode = 0U; fineNode < fineLevel.aggregateCount; ++fineNode) {
        const std::uint32_t parentNode = fineLevel.parentAggregateByChild[fineNode];
        detail::accumulateBlock3x3(coarseLevelOut.diagonalBlocks[parentNode], fineLevel.diagonalBlocks[fineNode]);
        const std::uint32_t rowBegin = fineLevel.rowOffsets[fineNode];
        const std::uint32_t rowEnd = fineLevel.rowOffsets[static_cast<std::size_t>(fineNode) + 1U];
        for (std::uint32_t slot = rowBegin; slot < rowEnd; ++slot) {
            const std::uint32_t parentNeighbor = fineLevel.parentAggregateByChild[fineLevel.neighborAggregates[slot]];
            if (parentNeighbor == parentNode) {
                detail::accumulateBlock3x3(coarseLevelOut.diagonalBlocks[parentNode],
                                           fineLevel.offDiagonalBlocks[slot]);
                continue;
            }
            auto& row = rowEntries[parentNode];
            bool merged = false;
            for (auto& existing : row) {
                if (existing.neighborAggregate == parentNeighbor) {
                    detail::accumulateBlock3x3(existing.block, fineLevel.offDiagonalBlocks[slot]);
                    merged = true;
                    break;
                }
            }
            if (!merged) {
                row.push_back(CoarseBlockEntry{
                    .neighborAggregate = parentNeighbor,
                    .block = fineLevel.offDiagonalBlocks[slot],
                });
            }
        }
    }

    for (std::uint32_t coarseNode = 0U; coarseNode < coarseAggregateCount; ++coarseNode) {
        if (!detail::finalizeDiagonalBlock3x3(coarseLevelOut.diagonalBlocks[coarseNode],
                                              coarseLevelOut.inverseDiagonalBlocks[coarseNode])) {
            return false;
        }
        std::ranges::sort(rowEntries[coarseNode], {}, &CoarseBlockEntry::neighborAggregate);
    }
    packSortedBlockRows(coarseAggregateCount, rowEntries, coarseLevelOut);

    fineLevel.fineOffDiagonalToCoarseSlot.assign(fineLevel.offDiagonalBlocks.size(),
                                                 detail::rigidPlateCoarseSentinelSlot);
    for (std::uint32_t fineNode = 0U; fineNode < fineLevel.aggregateCount; ++fineNode) {
        const std::uint32_t parentNode = fineLevel.parentAggregateByChild[fineNode];
        const std::uint32_t coarseBegin = coarseLevelOut.rowOffsets[parentNode];
        const std::uint32_t coarseEnd = coarseLevelOut.rowOffsets[static_cast<std::size_t>(parentNode) + 1U];
        const std::uint32_t fineBegin = fineLevel.rowOffsets[fineNode];
        const std::uint32_t fineEnd = fineLevel.rowOffsets[static_cast<std::size_t>(fineNode) + 1U];
        for (std::uint32_t fineSlot = fineBegin; fineSlot < fineEnd; ++fineSlot) {
            const std::uint32_t parentNeighbor =
                fineLevel.parentAggregateByChild[fineLevel.neighborAggregates[fineSlot]];
            if (parentNeighbor == parentNode) {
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
    return true;
}

} // namespace

bool buildRigidPlateMultigridHierarchy(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                       const MembraneSolverWorkspace& membraneWorkspace,
                                       std::span<const double> cellBasalStiffnessNewtonsPerMeter,
                                       std::span<const double> edgeSpringStiffnessNewtonsPerMeter,
                                       RigidPlateMultigridHierarchy& hierarchyInOut,
                                       RigidPlateMultigridWorkspace& workspaceInOut, core::WorkQueue* workQueue) {
    hierarchyInOut.reset();
    const std::uint32_t cellCount = grid.totalCellCount;
    if (cellCount == 0U || !membraneWorkspace.geometry || membraneWorkspace.inverseBlocks.size() != cellCount ||
        cellBasalStiffnessNewtonsPerMeter.size() != cellCount ||
        edgeSpringStiffnessNewtonsPerMeter.size() != grid.edges.size()) {
        return false;
    }

    hierarchyInOut.fineCellCount = cellCount;
    const std::uint32_t firstLevelCount = detail::aggregateFineCellsByStrength(
        grid, membraneWorkspace.geometry->neighborIndices, edgeSpringStiffnessNewtonsPerMeter,
        detail::rigidPlateStrongConnectionThreshold, workspaceInOut.buildCellMaximumStiffness,
        hierarchyInOut.fineCellToFirstLevelAggregate, workQueue);
    if (firstLevelCount == 0U) {
        return false;
    }
    detail::buildChildIndexRanges(hierarchyInOut.fineCellToFirstLevelAggregate, firstLevelCount,
                                  hierarchyInOut.firstLevelChildOffsets, hierarchyInOut.firstLevelChildCells);

    RigidPlateMultigridLevel firstLevel{};
    if (!assembleFirstLevelGalerkin(grid, cellBasalStiffnessNewtonsPerMeter, edgeSpringStiffnessNewtonsPerMeter,
                                    hierarchyInOut, firstLevelCount, firstLevel, workQueue)) {
        return false;
    }
    hierarchyInOut.coarseLevels.push_back(std::move(firstLevel));

    while (hierarchyInOut.coarseLevels.back().aggregateCount > detail::rigidPlateCoarsestDirectAggregateLimit &&
           hierarchyInOut.coarseLevels.size() < detail::rigidPlateMaximumCoarseLevelCount) {
        RigidPlateMultigridLevel& fineLevel = hierarchyInOut.coarseLevels.back();
        std::vector<std::uint32_t> parentByAggregate;
        std::uint32_t coarseCount = detail::aggregateCoarseLevelByStrength(
            fineLevel, detail::rigidPlateCoarseStrongConnectionThreshold, 12U, parentByAggregate);
        if (coarseCount >= static_cast<std::uint32_t>(static_cast<double>(fineLevel.aggregateCount) * 0.45)) {
            // Once intact plates collapse into single aggregates, merge across weak boundaries to reach <= 64 nodes.
            coarseCount = detail::aggregateCoarseLevelByStrength(fineLevel, 0.0, 12U, parentByAggregate);
        }
        if (coarseCount == 0U ||
            coarseCount >= static_cast<std::uint32_t>(static_cast<double>(fineLevel.aggregateCount) * 0.85)) {
            break;
        }
        fineLevel.parentAggregateByChild = std::move(parentByAggregate);
        detail::buildChildIndexRanges(fineLevel.parentAggregateByChild, coarseCount, fineLevel.childOffsetsByParent,
                                      fineLevel.childIndicesByParent);
        RigidPlateMultigridLevel nextLevel{};
        if (!coarsenRigidPlateLevel(fineLevel, coarseCount, nextLevel)) {
            return false;
        }
        hierarchyInOut.coarseLevels.push_back(std::move(nextLevel));
    }

    detail::finalizeRigidPlateCoarsestFactorAndWorkspace(hierarchyInOut, workspaceInOut);
    hierarchyInOut.isValid = true;
    return true;
}

} // namespace derivean::simulation::columnFracture
