#include "column-fracture/fn/RigidPlateMultigrid.hpp"

#include "column-fracture/fn/MembraneSolverOperators.hpp"
#include "column-fracture/fn/RigidPlateMultigridInternal.hpp"
#include "spherical-multigrid/fn/DenseCholeskySolver.hpp"

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnFracture {

namespace detail {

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

} // namespace detail

bool refreshRigidPlateMultigridValues(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                      const MembraneSolverWorkspace& membraneWorkspace,
                                      std::span<const double> cellBasalStiffnessNewtonsPerMeter,
                                      std::span<const double> edgeSpringStiffnessNewtonsPerMeter,
                                      RigidPlateMultigridHierarchy& hierarchyInOut,
                                      RigidPlateMultigridWorkspace& workspaceInOut, core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = grid.totalCellCount;
    if (!hierarchyInOut.isValid || hierarchyInOut.fineCellCount != cellCount || hierarchyInOut.coarseLevels.empty() ||
        membraneWorkspace.inverseBlocks.size() != cellCount || cellBasalStiffnessNewtonsPerMeter.size() != cellCount ||
        edgeSpringStiffnessNewtonsPerMeter.size() != grid.edges.size()) {
        return false;
    }

    RigidPlateMultigridLevel& firstLevel = hierarchyInOut.coarseLevels.front();
    const std::uint32_t firstLevelCount = firstLevel.aggregateCount;
    std::atomic<bool> hasRefreshFailure{false};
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
                detail::accumulateFirstLevelAggregateGalerkin(
                    grid, cellBasalStiffnessNewtonsPerMeter, edgeSpringStiffnessNewtonsPerMeter, hierarchyInOut,
                    aggregateIndex, diagonal,
                    [&](std::uint32_t neighborAggregate, const core::Vector3Double& selfLever,
                        const core::Vector3Double& neighborLever, double stiffness) noexcept {
                        for (std::uint32_t coarseSlot = rowBegin; coarseSlot < rowEnd; ++coarseSlot) {
                            if (firstLevel.neighborAggregates[coarseSlot] == neighborAggregate) {
                                detail::accumulateOuterProduct3x3(firstLevel.offDiagonalBlocks[coarseSlot], selfLever,
                                                                  neighborLever, stiffness);
                                return;
                            }
                        }
                        // Edge transitioned 0 -> >0 stiffness without a cached sparsity slot; force full rebuild.
                        hasRefreshFailure.store(true, std::memory_order_relaxed);
                    });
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

    for (std::size_t levelIndex = 0U; levelIndex + 1U < hierarchyInOut.coarseLevels.size(); ++levelIndex) {
        const RigidPlateMultigridLevel& fineLevel = hierarchyInOut.coarseLevels[levelIndex];
        RigidPlateMultigridLevel& coarseLevel = hierarchyInOut.coarseLevels[levelIndex + 1U];
        std::ranges::fill(coarseLevel.diagonalBlocks, SymmetricBlock3x3Double{});
        std::ranges::fill(coarseLevel.offDiagonalBlocks, SymmetricBlock3x3Double{});
        for (std::uint32_t fineNode = 0U; fineNode < fineLevel.aggregateCount; ++fineNode) {
            const std::uint32_t parentNode = fineLevel.parentAggregateByChild[fineNode];
            detail::accumulateBlock3x3(coarseLevel.diagonalBlocks[parentNode], fineLevel.diagonalBlocks[fineNode]);
            const std::uint32_t rowBegin = fineLevel.rowOffsets[fineNode];
            const std::uint32_t rowEnd = fineLevel.rowOffsets[static_cast<std::size_t>(fineNode) + 1U];
            for (std::uint32_t slot = rowBegin; slot < rowEnd; ++slot) {
                const std::uint32_t mappedSlot = fineLevel.fineOffDiagonalToCoarseSlot[slot];
                if (mappedSlot == detail::rigidPlateCoarseSentinelSlot) {
                    detail::accumulateBlock3x3(coarseLevel.diagonalBlocks[parentNode],
                                               fineLevel.offDiagonalBlocks[slot]);
                } else {
                    detail::accumulateBlock3x3(coarseLevel.offDiagonalBlocks[mappedSlot],
                                               fineLevel.offDiagonalBlocks[slot]);
                }
            }
        }
        for (std::uint32_t coarseNode = 0U; coarseNode < coarseLevel.aggregateCount; ++coarseNode) {
            if (!detail::finalizeDiagonalBlock3x3(coarseLevel.diagonalBlocks[coarseNode],
                                                  coarseLevel.inverseDiagonalBlocks[coarseNode])) {
                hierarchyInOut.isValid = false;
                return false;
            }
        }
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
                                                 core::WorkQueue* workQueue) {
    workspace.useRigidPlateMultigrid = false;
    if (rebuildPreconditionerTopology) {
        workspace.rigidPlateMultigridHierarchy.reset();
    }
    if (!enableRigidPlateCoarsePreconditioner || grid.subdivisionLevel < 5U || grid.edges.empty()) {
        workspace.rigidPlateMultigridHierarchy.reset();
        return false;
    }
    const std::size_t edgeCount = grid.edges.size();
    bool activateRigidMultigrid = false;
    if (edgeDamageForCoarsePlates.size() == edgeCount) {
        std::size_t fracturedEdgeCount = 0U;
        for (const double damage : edgeDamageForCoarsePlates) {
            if (damage >= 0.35) {
                ++fracturedEdgeCount;
            }
        }
        activateRigidMultigrid = (fracturedEdgeCount * 50U >= edgeCount);
    } else if (edgeSpringStiffnessNewtonsPerMeter.size() == edgeCount) {
        double maximumStiffness = 0.0;
        for (const double stiffness : edgeSpringStiffnessNewtonsPerMeter) {
            maximumStiffness = std::max(maximumStiffness, stiffness);
        }
        if (maximumStiffness > 0.0) {
            const double weakThreshold = 0.05 * maximumStiffness;
            std::size_t weakEdgeCount = 0U;
            for (const double stiffness : edgeSpringStiffnessNewtonsPerMeter) {
                if (stiffness > 0.0 && stiffness <= weakThreshold) {
                    ++weakEdgeCount;
                }
            }
            activateRigidMultigrid = (weakEdgeCount * 50U >= edgeCount);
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
    workspace.useRigidPlateMultigrid = rigidHierarchyReady;
    return true;
}

} // namespace derivean::simulation::columnFracture
