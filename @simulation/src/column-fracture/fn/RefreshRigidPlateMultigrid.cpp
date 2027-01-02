#include "column-fracture/fn/RigidPlateMultigrid.hpp"

#include "column-fracture/fn/MembraneSolverOperators.hpp"
#include "column-fracture/fn/RigidPlateMultigridInternal.hpp"

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnFracture {

bool refreshRigidPlateMultigridValues(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                      const MembraneSolverWorkspace& membraneWorkspace,
                                      std::span<const double> cellBasalStiffnessNewtonsPerMeter,
                                      std::span<const double> edgeSpringStiffnessNewtonsPerMeter,
                                      RigidPlateMultigridHierarchy& hierarchyInOut,
                                      RigidPlateMultigridWorkspace& workspaceInOut, core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = grid.totalCellCount;
    if (!hierarchyInOut.isValid || hierarchyInOut.fineCellCount != cellCount || hierarchyInOut.coarseLevels.empty() ||
        !membraneWorkspace.geometry || membraneWorkspace.inverseBlocks.size() != cellCount ||
        cellBasalStiffnessNewtonsPerMeter.size() != cellCount ||
        edgeSpringStiffnessNewtonsPerMeter.size() != grid.edges.size()) {
        return false;
    }

    RigidPlateMultigridLevel& firstLevel = hierarchyInOut.coarseLevels.front();
    const std::uint32_t firstLevelCount = firstLevel.aggregateCount;
    std::atomic<bool> hasRefreshFailure{false};
    const bool useCachedBoundaryEdges =
        !hierarchyInOut.hasZeroStiffnessBoundaryEdge &&
        hierarchyInOut.firstLevelBoundaryEdgeOffsets.size() == static_cast<std::size_t>(firstLevelCount) + 1U;
    const auto* cellDirections = grid.cellDirections.data();
    const double* basalPointer = cellBasalStiffnessNewtonsPerMeter.data();
    const double* springPointer = edgeSpringStiffnessNewtonsPerMeter.data();
    const auto* childOffsets = hierarchyInOut.firstLevelChildOffsets.data();
    const auto* childCells = hierarchyInOut.firstLevelChildCells.data();
    const auto* boundaryOffsets =
        useCachedBoundaryEdges ? hierarchyInOut.firstLevelBoundaryEdgeOffsets.data() : nullptr;
    const auto* boundaryEdges = useCachedBoundaryEdges ? hierarchyInOut.firstLevelBoundaryEdges.data() : nullptr;
    detail::dispatchAggregateChunks(
        firstLevelCount, detail::rigidPlateFirstLevelAssemblyThreshold, workQueue,
        [&](std::uint32_t beginAggregate, std::uint32_t endAggregate) noexcept {
            for (std::uint32_t aggregateIndex = beginAggregate; aggregateIndex < endAggregate; ++aggregateIndex) {
                const std::uint32_t rowBegin = firstLevel.rowOffsets[aggregateIndex];
                const std::uint32_t rowEnd = firstLevel.rowOffsets[static_cast<std::size_t>(aggregateIndex) + 1U];
                for (std::uint32_t slot = rowBegin; slot < rowEnd; ++slot) {
                    firstLevel.offDiagonalBlocks[slot] = SymmetricBlock3x3Double{};
                }
                SymmetricBlock3x3Double diagonal{};
                if (useCachedBoundaryEdges) {
                    const std::uint32_t childBegin = childOffsets[aggregateIndex];
                    const std::uint32_t childEnd = childOffsets[static_cast<std::size_t>(aggregateIndex) + 1U];
                    for (std::uint32_t childSlot = childBegin; childSlot < childEnd; ++childSlot) {
                        const std::uint32_t cellIndex = childCells[childSlot];
                        detail::accumulateBasalProjection3x3(diagonal, cellDirections[cellIndex],
                                                             basalPointer[cellIndex]);
                    }
                    const std::uint32_t boundaryBegin = boundaryOffsets[aggregateIndex];
                    const std::uint32_t boundaryEnd = boundaryOffsets[static_cast<std::size_t>(aggregateIndex) + 1U];
                    for (std::uint32_t boundarySlot = boundaryBegin; boundarySlot < boundaryEnd; ++boundarySlot) {
                        const auto& boundary = boundaryEdges[boundarySlot];
                        const double stiffness = springPointer[boundary.edgeIndex];
                        if (!(stiffness > 0.0)) {
                            continue;
                        }
                        detail::accumulateOuterProduct3x3(diagonal, boundary.selfLever, boundary.selfLever, stiffness);
                        detail::accumulateOuterProduct3x3(firstLevel.offDiagonalBlocks[boundary.offDiagonalSlot],
                                                          boundary.selfLever, boundary.neighborLever, stiffness);
                    }
                } else {
                    detail::accumulateFirstLevelAggregateGalerkin(
                        grid, *membraneWorkspace.geometry, cellBasalStiffnessNewtonsPerMeter,
                        edgeSpringStiffnessNewtonsPerMeter, hierarchyInOut, aggregateIndex, diagonal,
                        [&](std::uint32_t, std::uint32_t neighborAggregate, const core::Vector3Double& selfLever,
                            const core::Vector3Double& neighborLever, double stiffness) noexcept {
                            for (std::uint32_t coarseSlot = rowBegin; coarseSlot < rowEnd; ++coarseSlot) {
                                if (firstLevel.neighborAggregates[coarseSlot] == neighborAggregate) {
                                    detail::accumulateOuterProduct3x3(firstLevel.offDiagonalBlocks[coarseSlot],
                                                                      selfLever, neighborLever, stiffness);
                                    return;
                                }
                            }
                            hasRefreshFailure.store(true, std::memory_order_relaxed);
                        });
                }
                if (hasRefreshFailure.load(std::memory_order_relaxed) ||
                    !detail::finalizeDiagonalBlock3x3(diagonal, firstLevel.inverseDiagonalBlocks[aggregateIndex])) {
                    hasRefreshFailure.store(true, std::memory_order_relaxed);
                    return;
                }
                firstLevel.diagonalBlocks[aggregateIndex] = diagonal;
            }
        });
    if (hasRefreshFailure.load(std::memory_order_relaxed)) {
        hierarchyInOut.isValid = false;
        return false;
    }

    if (!detail::refreshCoarseRigidPlateLevels(hierarchyInOut, workQueue)) {
        return false;
    }

    detail::finalizeRigidPlateCoarsestFactorAndWorkspace(hierarchyInOut, workspaceInOut);
    return true;
}

bool tryPrepareRigidPlateMultigridPreconditioner(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                 std::span<const double> cellBasalStiffnessNewtonsPerMeter,
                                                 std::span<const double> edgeSpringStiffnessNewtonsPerMeter,
                                                 std::span<const double> edgeDamageForCoarsePlates,
                                                 bool enableRigidPlateCoarsePreconditioner, bool rebuildPreconditioner,
                                                 bool rebuildPreconditionerTopology, MembraneSolverWorkspace& workspace,
                                                 core::WorkQueue* workQueue,
                                                 std::uint32_t minimumRigidPlateMultigridSubdivisionLevel) {
    workspace.useRigidPlateMultigrid = false;
    if (rebuildPreconditionerTopology) {
        workspace.rigidPlateMultigridHierarchy.reset();
    }
    if (!enableRigidPlateCoarsePreconditioner || grid.subdivisionLevel < minimumRigidPlateMultigridSubdivisionLevel ||
        grid.edges.empty()) {
        workspace.rigidPlateMultigridHierarchy.reset();
        return false;
    }
    const std::size_t edgeCount = grid.edges.size();
    constexpr std::size_t minimumFracturedEdgesForRigidPlateMultigrid = 24U;
    bool activateRigidMultigrid = false;
    if (edgeDamageForCoarsePlates.size() == edgeCount) {
        std::size_t fracturedEdgeCount = 0U;
        for (const double damage : edgeDamageForCoarsePlates) {
            if (damage >= 0.35 && ++fracturedEdgeCount >= minimumFracturedEdgesForRigidPlateMultigrid) {
                activateRigidMultigrid = true;
                break;
            }
        }
    } else if (edgeSpringStiffnessNewtonsPerMeter.size() == edgeCount) {
        double maximumStiffness = 0.0;
        for (const double stiffness : edgeSpringStiffnessNewtonsPerMeter) {
            maximumStiffness = std::max(maximumStiffness, stiffness);
        }
        if (maximumStiffness > 0.0) {
            const double weakThreshold = 0.05 * maximumStiffness;
            std::size_t weakEdgeCount = 0U;
            for (const double stiffness : edgeSpringStiffnessNewtonsPerMeter) {
                if (stiffness > 0.0 && stiffness <= weakThreshold &&
                    ++weakEdgeCount >= minimumFracturedEdgesForRigidPlateMultigrid) {
                    activateRigidMultigrid = true;
                    break;
                }
            }
        }
    }
    if (!activateRigidMultigrid) {
        workspace.rigidPlateMultigridHierarchy.reset();
        return false;
    }

    detail::refreshCompactStiffnessAndPreconditioner(grid, cellBasalStiffnessNewtonsPerMeter,
                                                     edgeSpringStiffnessNewtonsPerMeter, workspace, true, workQueue);
    workspace.hasValidMultigridHierarchy = false;
    workspace.coarseSpace.isValid = false;
    const bool existingHierarchyMatches = workspace.rigidPlateMultigridHierarchy.isValid &&
                                          workspace.rigidPlateMultigridHierarchy.fineCellCount == grid.totalCellCount;
    bool rigidHierarchyReady = existingHierarchyMatches;
    if (rebuildPreconditionerTopology || !existingHierarchyMatches) {
        rigidHierarchyReady = buildRigidPlateMultigridHierarchy(
            grid, workspace, cellBasalStiffnessNewtonsPerMeter, edgeSpringStiffnessNewtonsPerMeter,
            workspace.rigidPlateMultigridHierarchy, workspace.rigidPlateMultigridWorkspace, workQueue);
    } else if (rebuildPreconditioner) {
        rigidHierarchyReady = refreshRigidPlateMultigridValues(
            grid, workspace, cellBasalStiffnessNewtonsPerMeter, edgeSpringStiffnessNewtonsPerMeter,
            workspace.rigidPlateMultigridHierarchy, workspace.rigidPlateMultigridWorkspace, workQueue);
        if (!rigidHierarchyReady) {
            rigidHierarchyReady = buildRigidPlateMultigridHierarchy(
                grid, workspace, cellBasalStiffnessNewtonsPerMeter, edgeSpringStiffnessNewtonsPerMeter,
                workspace.rigidPlateMultigridHierarchy, workspace.rigidPlateMultigridWorkspace, workQueue);
        }
    }
    if (!rigidHierarchyReady) {
        workspace.rigidPlateMultigridHierarchy.reset();
        return false;
    }
    workspace.useRigidPlateMultigrid = true;
    // Release superseded geometric multigrid and coarse-space buffers once rigid-plate AMG owns the solve (~25 MB @
    // L6).
    if (!workspace.multigridDiagonalBlocks.empty() || !workspace.multigridHierarchy.coarseLevels.empty() ||
        !workspace.coarseSpace.cellPlateIndices.empty()) {
        std::vector<sphericalMultigrid::Block2x2>{}.swap(workspace.multigridDiagonalBlocks);
        std::vector<sphericalMultigrid::Block2x2>{}.swap(workspace.multigridOffDiagonalBlocks);
        workspace.multigridHierarchy = {};
        workspace.multigridBuildScratch = {};
        workspace.multigridWorkspace = {};
        workspace.coarseSpace = {};
    }
    return true;
}

} // namespace derivean::simulation::columnFracture
