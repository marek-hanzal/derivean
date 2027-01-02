// Cohesive 3-DOF rigid-plate algebraic multigrid hierarchy builder (281 lines): performs fine strength aggregation,
// parallel first-level Killing-invariant Galerkin assembly with pooled scratch, and recursive coarse-level
// construction.
#include "column-fracture/fn/RigidPlateMultigrid.hpp"

#include "column-fracture/fn/AggregateRigidPlateLevel.hpp"
#include "column-fracture/fn/RigidPlateMultigridInternal.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include "work-queue/service/WorkQueue.hpp"
#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace derivean::simulation::columnFracture {
namespace {

[[nodiscard]] bool assembleFirstLevelGalerkin(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                              const CompactMembraneGeometry& compactGeometry,
                                              std::span<const double> cellBasalStiffnessNewtonsPerMeter,
                                              std::span<const double> edgeSpringStiffnessNewtonsPerMeter,
                                              RigidPlateMultigridHierarchy& hierarchy, std::uint32_t firstLevelCount,
                                              RigidPlateMultigridLevel& firstLevelOut,
                                              RigidPlateMultigridWorkspace& workspace, core::WorkQueue* workQueue) {
    firstLevelOut = RigidPlateMultigridLevel{};
    firstLevelOut.aggregateCount = firstLevelCount;
    firstLevelOut.diagonalBlocks.assign(firstLevelCount, SymmetricBlock3x3Double{});
    firstLevelOut.inverseDiagonalBlocks.resize(firstLevelCount);

    struct ScopedFirstLevelAssemblyCleanup final {
        RigidPlateMultigridWorkspace& workspace;

        ~ScopedFirstLevelAssemblyCleanup() noexcept {
            std::vector<FirstLevelAssemblyChunkBuffer>{}.swap(workspace.buildFirstLevelChunkBuffers);
            scratchMemory::returnPooledVector(workspace.buildFirstLevelRowCounts);
            scratchMemory::returnPooledVector(workspace.buildFirstLevelBoundaryCounts);
        }
    };

    scratchMemory::borrowPooledVector(workspace.buildFirstLevelRowCounts, firstLevelCount);
    scratchMemory::borrowPooledVector(workspace.buildFirstLevelBoundaryCounts, firstLevelCount);
    const ScopedFirstLevelAssemblyCleanup assemblyCleanup{workspace};

    const std::size_t chunkSize = detail::rigidPlateParallelAggregateChunkSize;
    const std::size_t chunkCount = (static_cast<std::size_t>(firstLevelCount) + chunkSize - 1U) / chunkSize;
    workspace.buildFirstLevelChunkBuffers.resize(chunkCount);
    workspace.buildFirstLevelRowCounts.assign(firstLevelCount, 0U);
    workspace.buildFirstLevelBoundaryCounts.assign(firstLevelCount, 0U);
    auto* chunkBuffers = workspace.buildFirstLevelChunkBuffers.data();
    std::uint32_t* rowCounts = workspace.buildFirstLevelRowCounts.data();
    std::uint32_t* boundaryCounts = workspace.buildFirstLevelBoundaryCounts.data();
    std::atomic<bool> hasSingularDiagonal{false};
    std::atomic<bool> sawAnyZeroStiffnessBoundary{false};

    const auto runChunkAssembly = [&](std::size_t chunkIndex) {
        const std::uint32_t beginAggregate = static_cast<std::uint32_t>(chunkIndex * chunkSize);
        const std::uint32_t endAggregate = static_cast<std::uint32_t>(
            std::min<std::size_t>(static_cast<std::size_t>(beginAggregate) + chunkSize, firstLevelCount));
        auto& buffer = chunkBuffers[chunkIndex];
        buffer.entries.clear();
        buffer.boundaryEdges.clear();
        buffer.entries.reserve(static_cast<std::size_t>(endAggregate - beginAggregate) * 8U);
        buffer.boundaryEdges.reserve(static_cast<std::size_t>(endAggregate - beginAggregate) * 16U);
        buffer.localRow.reserve(24U);
        buffer.localBoundaries.reserve(48U);
        bool localZeroStiffnessBoundary = false;

        for (std::uint32_t aggregateIndex = beginAggregate; aggregateIndex < endAggregate; ++aggregateIndex) {
            SymmetricBlock3x3Double diagonal{};
            buffer.localRow.clear();
            buffer.localBoundaries.clear();
            detail::accumulateFirstLevelAggregateGalerkin(
                grid, compactGeometry, cellBasalStiffnessNewtonsPerMeter, edgeSpringStiffnessNewtonsPerMeter, hierarchy,
                aggregateIndex, diagonal,
                [&](std::uint32_t edgeIndex, std::uint32_t neighborAggregate, const core::Vector3Double& selfLever,
                    const core::Vector3Double& neighborLever, double stiffness) {
                    buffer.localBoundaries.push_back(RigidPlateBoundaryEdge{
                        .edgeIndex = edgeIndex,
                        .offDiagonalSlot = neighborAggregate,
                        .selfLever = selfLever,
                        .neighborLever = neighborLever,
                    });
                    for (auto& existing : buffer.localRow) {
                        if (existing.neighborAggregate == neighborAggregate) {
                            detail::accumulateOuterProduct3x3(existing.block, selfLever, neighborLever, stiffness);
                            return;
                        }
                    }
                    SymmetricBlock3x3Double offDiagonalBlock{};
                    detail::accumulateOuterProduct3x3(offDiagonalBlock, selfLever, neighborLever, stiffness);
                    buffer.localRow.push_back(
                        FirstLevelGalerkinEntry{.neighborAggregate = neighborAggregate, .block = offDiagonalBlock});
                },
                &localZeroStiffnessBoundary);
            if (!detail::finalizeDiagonalBlock3x3(diagonal, firstLevelOut.inverseDiagonalBlocks[aggregateIndex])) {
                hasSingularDiagonal.store(true, std::memory_order_relaxed);
                return;
            }
            firstLevelOut.diagonalBlocks[aggregateIndex] = diagonal;
            std::ranges::sort(buffer.localRow, {}, &FirstLevelGalerkinEntry::neighborAggregate);
            for (auto& boundary : buffer.localBoundaries) {
                const std::uint32_t neighborAggregate = boundary.offDiagonalSlot;
                for (std::uint32_t localSlot = 0U; localSlot < static_cast<std::uint32_t>(buffer.localRow.size());
                     ++localSlot) {
                    if (buffer.localRow[localSlot].neighborAggregate == neighborAggregate) {
                        boundary.offDiagonalSlot = localSlot;
                        break;
                    }
                }
            }
            rowCounts[aggregateIndex] = static_cast<std::uint32_t>(buffer.localRow.size());
            boundaryCounts[aggregateIndex] = static_cast<std::uint32_t>(buffer.localBoundaries.size());
            buffer.entries.insert(buffer.entries.end(), buffer.localRow.begin(), buffer.localRow.end());
            buffer.boundaryEdges.insert(buffer.boundaryEdges.end(), buffer.localBoundaries.begin(),
                                        buffer.localBoundaries.end());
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
    firstLevelOut.rowOffsets.assign(static_cast<std::size_t>(firstLevelCount) + 1U, 0U);
    hierarchy.firstLevelBoundaryEdgeOffsets.assign(static_cast<std::size_t>(firstLevelCount) + 1U, 0U);
    for (std::uint32_t aggregateIndex = 0U; aggregateIndex < firstLevelCount; ++aggregateIndex) {
        firstLevelOut.rowOffsets[static_cast<std::size_t>(aggregateIndex) + 1U] =
            firstLevelOut.rowOffsets[aggregateIndex] + rowCounts[aggregateIndex];
        hierarchy.firstLevelBoundaryEdgeOffsets[static_cast<std::size_t>(aggregateIndex) + 1U] =
            hierarchy.firstLevelBoundaryEdgeOffsets[aggregateIndex] + boundaryCounts[aggregateIndex];
    }
    firstLevelOut.neighborAggregates.resize(firstLevelOut.rowOffsets.back());
    firstLevelOut.offDiagonalBlocks.resize(firstLevelOut.rowOffsets.back());
    firstLevelOut.upperTriangleOffsets.resize(firstLevelCount);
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
            std::uint32_t upperOffset = rowBegin + rowLength;
            bool foundUpper = false;
            for (std::uint32_t offset = 0U; offset < rowLength; ++offset) {
                const auto& entry = buffer.entries[entryCursor++];
                if (!foundUpper && entry.neighborAggregate > aggregateIndex) {
                    upperOffset = rowBegin + offset;
                    foundUpper = true;
                }
                firstLevelOut.neighborAggregates[rowBegin + offset] = entry.neighborAggregate;
                firstLevelOut.offDiagonalBlocks[rowBegin + offset] = entry.block;
            }
            firstLevelOut.upperTriangleOffsets[aggregateIndex] = upperOffset;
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

    struct ScopedHierarchyBuildScratchCleanup final {
        RigidPlateMultigridWorkspace& workspace;

        ~ScopedHierarchyBuildScratchCleanup() noexcept {
            scratchMemory::returnPooledVector(workspace.buildCellMaximumStiffness);
            scratchMemory::returnPooledVector(workspace.buildChildWriteCursors);
            scratchMemory::returnPooledVector(workspace.buildAggregateSizes);
            scratchMemory::returnPooledVector(workspace.buildRemappedIdentifiers);
            scratchMemory::returnPooledVector(workspace.buildCoarseMaximumCouplingSquared);
            scratchMemory::returnPooledVector(workspace.buildCoarseEdgeCouplingSquared);
            scratchMemory::returnPooledVector(workspace.buildParentByAggregateScratch);
        }
    };

    scratchMemory::borrowPooledVector(workspaceInOut.buildCellMaximumStiffness, cellCount);
    scratchMemory::borrowPooledVector(workspaceInOut.buildChildWriteCursors, cellCount);
    scratchMemory::borrowPooledVector(workspaceInOut.buildAggregateSizes, cellCount);
    scratchMemory::borrowPooledVector(workspaceInOut.buildRemappedIdentifiers, cellCount);
    scratchMemory::borrowPooledVector(workspaceInOut.buildCoarseMaximumCouplingSquared, cellCount);
    scratchMemory::borrowPooledVector(workspaceInOut.buildCoarseEdgeCouplingSquared, cellCount);
    scratchMemory::borrowPooledVector(workspaceInOut.buildParentByAggregateScratch, cellCount);
    const ScopedHierarchyBuildScratchCleanup buildScratchCleanup{workspaceInOut};

    hierarchyInOut.fineCellCount = cellCount;
    const std::uint32_t firstLevelCount =
        detail::aggregateFineCellsByStrength(grid, *membraneWorkspace.geometry, edgeSpringStiffnessNewtonsPerMeter,
                                             detail::rigidPlateStrongConnectionThreshold, workspaceInOut,
                                             hierarchyInOut.fineCellToFirstLevelAggregate, workQueue);
    if (firstLevelCount == 0U) {
        return false;
    }
    detail::buildChildIndexRanges(hierarchyInOut.fineCellToFirstLevelAggregate, firstLevelCount,
                                  hierarchyInOut.firstLevelChildOffsets, hierarchyInOut.firstLevelChildCells,
                                  workspaceInOut.buildChildWriteCursors);

    RigidPlateMultigridLevel firstLevel{};
    if (!assembleFirstLevelGalerkin(grid, *membraneWorkspace.geometry, cellBasalStiffnessNewtonsPerMeter,
                                    edgeSpringStiffnessNewtonsPerMeter, hierarchyInOut, firstLevelCount, firstLevel,
                                    workspaceInOut, workQueue)) {
        return false;
    }
    hierarchyInOut.coarseLevels.push_back(std::move(firstLevel));

    while (hierarchyInOut.coarseLevels.back().aggregateCount > detail::rigidPlateCoarsestDirectAggregateLimit &&
           hierarchyInOut.coarseLevels.size() < detail::rigidPlateMaximumCoarseLevelCount) {
        RigidPlateMultigridLevel& fineLevel = hierarchyInOut.coarseLevels.back();
        std::uint32_t coarseCount =
            detail::aggregateCoarseLevelByStrength(fineLevel, detail::rigidPlateCoarseStrongConnectionThreshold, 12U,
                                                   workspaceInOut, workspaceInOut.buildParentByAggregateScratch);
        if (coarseCount >= static_cast<std::uint32_t>(static_cast<double>(fineLevel.aggregateCount) * 0.45)) {
            coarseCount = detail::aggregateCoarseLevelByStrength(fineLevel, 0.0, 12U, workspaceInOut,
                                                                 workspaceInOut.buildParentByAggregateScratch);
        }
        if (coarseCount == 0U ||
            coarseCount >= static_cast<std::uint32_t>(static_cast<double>(fineLevel.aggregateCount) * 0.85)) {
            break;
        }
        fineLevel.parentAggregateByChild.assign(workspaceInOut.buildParentByAggregateScratch.begin(),
                                                workspaceInOut.buildParentByAggregateScratch.end());
        detail::buildChildIndexRanges(fineLevel.parentAggregateByChild, coarseCount, fineLevel.childOffsetsByParent,
                                      fineLevel.childIndicesByParent, workspaceInOut.buildChildWriteCursors);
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
