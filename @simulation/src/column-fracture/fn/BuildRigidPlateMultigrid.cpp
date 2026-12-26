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

struct ChunkFirstLevelBuffer {
    std::vector<CoarseBlockEntry> entries;
    std::vector<RigidPlateBoundaryEdge> boundaryEdges;
};

[[nodiscard]] bool assembleFirstLevelGalerkin(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                              std::span<const double> cellBasalStiffnessNewtonsPerMeter,
                                              std::span<const double> edgeSpringStiffnessNewtonsPerMeter,
                                              RigidPlateMultigridHierarchy& hierarchy, std::uint32_t firstLevelCount,
                                              RigidPlateMultigridLevel& firstLevelOut, core::WorkQueue* workQueue) {
    firstLevelOut = RigidPlateMultigridLevel{};
    firstLevelOut.aggregateCount = firstLevelCount;
    firstLevelOut.diagonalBlocks.assign(firstLevelCount, SymmetricBlock3x3Double{});
    firstLevelOut.inverseDiagonalBlocks.resize(firstLevelCount);

    const std::size_t chunkSize = detail::rigidPlateParallelAggregateChunkSize;
    const std::size_t chunkCount = (static_cast<std::size_t>(firstLevelCount) + chunkSize - 1U) / chunkSize;
    std::vector<ChunkFirstLevelBuffer> chunkBuffers(chunkCount);
    std::vector<std::uint32_t> rowCounts(firstLevelCount, 0U);
    std::vector<std::uint32_t> boundaryCounts(firstLevelCount, 0U);
    std::atomic<bool> hasSingularDiagonal{false};
    std::atomic<bool> sawAnyZeroStiffnessBoundary{false};

    const auto runChunkAssembly = [&](std::size_t chunkIndex) {
        const std::uint32_t beginAggregate = static_cast<std::uint32_t>(chunkIndex * chunkSize);
        const std::uint32_t endAggregate = static_cast<std::uint32_t>(
            std::min<std::size_t>(static_cast<std::size_t>(beginAggregate) + chunkSize, firstLevelCount));
        auto& buffer = chunkBuffers[chunkIndex];
        buffer.entries.reserve(static_cast<std::size_t>(endAggregate - beginAggregate) * 8U);
        buffer.boundaryEdges.reserve(static_cast<std::size_t>(endAggregate - beginAggregate) * 16U);

        std::vector<CoarseBlockEntry> localRow;
        localRow.reserve(24U);
        std::vector<RigidPlateBoundaryEdge> localBoundaries;
        localBoundaries.reserve(48U);
        bool localZeroStiffnessBoundary = false;

        for (std::uint32_t aggregateIndex = beginAggregate; aggregateIndex < endAggregate; ++aggregateIndex) {
            SymmetricBlock3x3Double diagonal{};
            localRow.clear();
            localBoundaries.clear();
            detail::accumulateFirstLevelAggregateGalerkin(
                grid, cellBasalStiffnessNewtonsPerMeter, edgeSpringStiffnessNewtonsPerMeter, hierarchy, aggregateIndex,
                diagonal,
                [&](std::uint32_t edgeIndex, std::uint32_t neighborAggregate, const core::Vector3Double& selfLever,
                    const core::Vector3Double& neighborLever, double stiffness) {
                    localBoundaries.push_back(RigidPlateBoundaryEdge{
                        .edgeIndex = edgeIndex,
                        .offDiagonalSlot = neighborAggregate,
                        .selfLever = selfLever,
                        .neighborLever = neighborLever,
                    });
                    for (auto& existing : localRow) {
                        if (existing.neighborAggregate == neighborAggregate) {
                            detail::accumulateOuterProduct3x3(existing.block, selfLever, neighborLever, stiffness);
                            return;
                        }
                    }
                    SymmetricBlock3x3Double offDiagonalBlock{};
                    detail::accumulateOuterProduct3x3(offDiagonalBlock, selfLever, neighborLever, stiffness);
                    localRow.push_back(
                        CoarseBlockEntry{.neighborAggregate = neighborAggregate, .block = offDiagonalBlock});
                },
                &localZeroStiffnessBoundary);
            if (!detail::finalizeDiagonalBlock3x3(diagonal, firstLevelOut.inverseDiagonalBlocks[aggregateIndex])) {
                hasSingularDiagonal.store(true, std::memory_order_relaxed);
                return;
            }
            firstLevelOut.diagonalBlocks[aggregateIndex] = diagonal;
            std::ranges::sort(localRow, {}, &CoarseBlockEntry::neighborAggregate);
            for (auto& boundary : localBoundaries) {
                const std::uint32_t neighborAggregate = boundary.offDiagonalSlot;
                for (std::uint32_t localSlot = 0U; localSlot < static_cast<std::uint32_t>(localRow.size());
                     ++localSlot) {
                    if (localRow[localSlot].neighborAggregate == neighborAggregate) {
                        boundary.offDiagonalSlot = localSlot;
                        break;
                    }
                }
            }
            rowCounts[aggregateIndex] = static_cast<std::uint32_t>(localRow.size());
            boundaryCounts[aggregateIndex] = static_cast<std::uint32_t>(localBoundaries.size());
            buffer.entries.insert(buffer.entries.end(), localRow.begin(), localRow.end());
            buffer.boundaryEdges.insert(buffer.boundaryEdges.end(), localBoundaries.begin(), localBoundaries.end());
        }
        if (localZeroStiffnessBoundary) {
            sawAnyZeroStiffnessBoundary.store(true, std::memory_order_relaxed);
        }
    };

    if (workQueue != nullptr && firstLevelCount >= detail::rigidPlateFirstLevelAssemblyThreshold) {
        workQueue->runBatch(chunkCount, runChunkAssembly);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            runChunkAssembly(chunkIndex);
        }
    }
    if (hasSingularDiagonal.load(std::memory_order_relaxed)) {
        return false;
    }

    hierarchy.hasZeroStiffnessBoundaryEdge = sawAnyZeroStiffnessBoundary.load(std::memory_order_relaxed);
    firstLevelOut.rowOffsets.resize(static_cast<std::size_t>(firstLevelCount) + 1U, 0U);
    hierarchy.firstLevelBoundaryEdgeOffsets.resize(static_cast<std::size_t>(firstLevelCount) + 1U, 0U);
    for (std::uint32_t aggregateIndex = 0U; aggregateIndex < firstLevelCount; ++aggregateIndex) {
        firstLevelOut.rowOffsets[static_cast<std::size_t>(aggregateIndex) + 1U] =
            firstLevelOut.rowOffsets[aggregateIndex] + rowCounts[aggregateIndex];
        hierarchy.firstLevelBoundaryEdgeOffsets[static_cast<std::size_t>(aggregateIndex) + 1U] =
            hierarchy.firstLevelBoundaryEdgeOffsets[aggregateIndex] + boundaryCounts[aggregateIndex];
    }
    firstLevelOut.neighborAggregates.resize(firstLevelOut.rowOffsets.back());
    firstLevelOut.offDiagonalBlocks.resize(firstLevelOut.rowOffsets.back());
    hierarchy.firstLevelBoundaryEdges.resize(hierarchy.firstLevelBoundaryEdgeOffsets.back());

    const auto packChunk = [&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginAggregate = static_cast<std::uint32_t>(chunkIndex * chunkSize);
        const std::uint32_t endAggregate = static_cast<std::uint32_t>(
            std::min<std::size_t>(static_cast<std::size_t>(beginAggregate) + chunkSize, firstLevelCount));
        const auto& buffer = chunkBuffers[chunkIndex];
        std::size_t entryCursor = 0U;
        std::size_t boundaryCursor = 0U;
        for (std::uint32_t aggregateIndex = beginAggregate; aggregateIndex < endAggregate; ++aggregateIndex) {
            const std::uint32_t rowBegin = firstLevelOut.rowOffsets[aggregateIndex];
            const std::uint32_t rowLength = rowCounts[aggregateIndex];
            for (std::uint32_t offset = 0U; offset < rowLength; ++offset) {
                const auto& entry = buffer.entries[entryCursor++];
                firstLevelOut.neighborAggregates[rowBegin + offset] = entry.neighborAggregate;
                firstLevelOut.offDiagonalBlocks[rowBegin + offset] = entry.block;
            }
            const std::uint32_t boundaryBegin = hierarchy.firstLevelBoundaryEdgeOffsets[aggregateIndex];
            const std::uint32_t boundaryLength = boundaryCounts[aggregateIndex];
            for (std::uint32_t offset = 0U; offset < boundaryLength; ++offset) {
                RigidPlateBoundaryEdge boundary = buffer.boundaryEdges[boundaryCursor++];
                boundary.offDiagonalSlot += rowBegin;
                hierarchy.firstLevelBoundaryEdges[boundaryBegin + offset] = boundary;
            }
        }
    };

    if (workQueue != nullptr && firstLevelCount >= detail::rigidPlateFirstLevelAssemblyThreshold) {
        workQueue->runBatch(chunkCount, packChunk);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            packChunk(chunkIndex);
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
        if (!detail::coarsenRigidPlateLevel(fineLevel, coarseCount, nextLevel)) {
            return false;
        }
        hierarchyInOut.coarseLevels.push_back(std::move(nextLevel));
    }

    detail::finalizeRigidPlateCoarsestFactorAndWorkspace(hierarchyInOut, workspaceInOut);
    hierarchyInOut.isValid = true;
    return true;
}

} // namespace derivean::simulation::columnFracture
