#include "column-fracture/fn/MembraneSolverOperators.hpp"

#include "column-fracture/fn/RigidPlateCoarsePreconditioner.hpp"
#include "column-fracture/fn/RigidPlateMultigrid.hpp"
#include "spherical-multigrid/fn/BuildTangentBlockMultigrid.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnFracture::detail {
namespace {

[[nodiscard]] SymmetricBlock2x2 invertSymmetricBlock2x2(const SymmetricBlock2x2& diagonal) noexcept {
    const double determinant = diagonal.eastEast * diagonal.northNorth - diagonal.eastNorth * diagonal.eastNorth;
    if (determinant > 1.0e-30) {
        const double inverseDeterminant = 1.0 / determinant;
        return SymmetricBlock2x2{
            .eastEast = diagonal.northNorth * inverseDeterminant,
            .eastNorth = -diagonal.eastNorth * inverseDeterminant,
            .northNorth = diagonal.eastEast * inverseDeterminant,
        };
    }
    const double fallback = diagonal.eastEast > 1.0e-30 ? (1.0 / diagonal.eastEast) : 0.0;
    return SymmetricBlock2x2{
        .eastEast = fallback,
        .eastNorth = 0.0,
        .northNorth = fallback,
    };
}

} // namespace

void computeBlockJacobiInverseBlocks(std::uint32_t cellCount, MembraneSolverWorkspace& workspace,
                                     core::WorkQueue* workQueue) {
    const auto* diagonalPointer = workspace.diagonalBlocks.data();
    auto* inversePointer = workspace.inverseBlocks.data();
    dispatchCellChunks(cellCount, workQueue, [&](std::size_t, std::uint32_t begin, std::uint32_t end) noexcept {
        for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
            inversePointer[cellIndex] = invertSymmetricBlock2x2(diagonalPointer[cellIndex]);
        }
    });
}

void refreshCompactStiffnessAndPreconditioner(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                              std::span<const double> cellBasalStiffnessNewtonsPerMeter,
                                              std::span<const double> edgeSpringStiffnessNewtonsPerMeter,
                                              MembraneSolverWorkspace& workspace, bool computeInverseBlocks,
                                              core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = grid.totalCellCount;
    const auto* staticLinks = workspace.geometry->staticLinks.data();
    const auto* neighborCounts = grid.cellPolygonVertexCounts.data();
    auto* activeLinks = workspace.activeLinks.data();
    auto* diagonalPointer = workspace.diagonalBlocks.data();
    auto* inversePointer = workspace.inverseBlocks.data();

    dispatchCellChunks(cellCount, workQueue, [&](std::size_t, std::uint32_t begin, std::uint32_t end) noexcept {
        for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
            const double basalStiffness = cellBasalStiffnessNewtonsPerMeter[cellIndex];
            double diagonalEastEast = basalStiffness;
            double diagonalEastNorth = 0.0;
            double diagonalNorthNorth = basalStiffness;

            const std::uint8_t neighborCount = neighborCounts[cellIndex];
            const std::size_t baseSlot = static_cast<std::size_t>(cellIndex) * 6U;
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const auto& staticLink = staticLinks[baseSlot + slot];
                const double springStiffness = edgeSpringStiffnessNewtonsPerMeter[staticLink.edgeIndex];
                const double scaledSelfEast = springStiffness * staticLink.tangentSelfEast;
                const double scaledSelfNorth = springStiffness * staticLink.tangentSelfNorth;
                activeLinks[baseSlot + slot] = ActiveTangentMembraneLink{
                    .scaledTangentSelfEast = scaledSelfEast,
                    .scaledTangentSelfNorth = scaledSelfNorth,
                    .tangentNeighborEast = staticLink.tangentNeighborEast,
                    .tangentNeighborNorth = staticLink.tangentNeighborNorth,
                };
                diagonalEastEast += scaledSelfEast * staticLink.tangentSelfEast;
                diagonalEastNorth += scaledSelfEast * staticLink.tangentSelfNorth;
                diagonalNorthNorth += scaledSelfNorth * staticLink.tangentSelfNorth;
            }
            if (neighborCount < 6U) {
                activeLinks[baseSlot + 5U] = ActiveTangentMembraneLink{};
            }

            const SymmetricBlock2x2 diagonalBlock{
                .eastEast = diagonalEastEast,
                .eastNorth = diagonalEastNorth,
                .northNorth = diagonalNorthNorth,
            };
            diagonalPointer[cellIndex] = diagonalBlock;

            if (computeInverseBlocks) {
                inversePointer[cellIndex] = invertSymmetricBlock2x2(diagonalBlock);
            }
        }
    });
}

void packTangentBlockMultigridEntries(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                      MembraneSolverWorkspace& workspace, core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = grid.totalCellCount;
    const auto& geometry = *workspace.geometry;
    workspace.multigridDiagonalBlocks.resize(cellCount);
    workspace.multigridOffDiagonalBlocks.resize(geometry.csrNeighborCells.size());

    const auto* diagonalPointer = workspace.diagonalBlocks.data();
    const auto* activeLinks = workspace.activeLinks.data();
    const auto* rowOffsets = geometry.csrRowOffsets.data();
    auto* blockDiagonals = workspace.multigridDiagonalBlocks.data();
    auto* blockOffDiagonals = workspace.multigridOffDiagonalBlocks.data();

    dispatchCellChunks(cellCount, workQueue, [&](std::size_t, std::uint32_t begin, std::uint32_t end) noexcept {
        for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
            const auto diagonal = diagonalPointer[cellIndex];
            blockDiagonals[cellIndex] = sphericalMultigrid::Block2x2{diagonal.eastEast, diagonal.eastNorth,
                                                                     diagonal.eastNorth, diagonal.northNorth};
            const std::size_t rowBegin = rowOffsets[cellIndex];
            const std::size_t rowEnd = rowOffsets[static_cast<std::size_t>(cellIndex) + 1U];
            const std::size_t baseSlot = static_cast<std::size_t>(cellIndex) * 6U;
            for (std::size_t entry = rowBegin; entry < rowEnd; ++entry) {
                const auto& link = activeLinks[baseSlot + (entry - rowBegin)];
                blockOffDiagonals[entry] = sphericalMultigrid::Block2x2{
                    link.scaledTangentSelfEast * link.tangentNeighborEast,
                    link.scaledTangentSelfEast * link.tangentNeighborNorth,
                    link.scaledTangentSelfNorth * link.tangentNeighborEast,
                    link.scaledTangentSelfNorth * link.tangentNeighborNorth,
                };
            }
        }
    });
}

bool prepareMembranePreconditioner(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                   std::span<const double> cellBasalStiffnessNewtonsPerMeter,
                                   std::span<const double> edgeSpringStiffnessNewtonsPerMeter,
                                   std::span<const double> edgeDamageForCoarsePlates,
                                   bool enableRigidPlateCoarsePreconditioner, bool rebuildPreconditioner,
                                   bool rebuildPreconditionerTopology, std::size_t chunkCount,
                                   MembraneSolverWorkspace& workspace, core::WorkQueue* workQueue,
                                   std::uint32_t minimumRigidPlateMultigridSubdivisionLevel) {
    const std::uint32_t cellCount = grid.totalCellCount;
    if (tryPrepareRigidPlateMultigridPreconditioner(
            grid, cellBasalStiffnessNewtonsPerMeter, edgeSpringStiffnessNewtonsPerMeter, edgeDamageForCoarsePlates,
            enableRigidPlateCoarsePreconditioner, rebuildPreconditioner, rebuildPreconditionerTopology, workspace,
            workQueue, minimumRigidPlateMultigridSubdivisionLevel)) {
        return false;
    }

    // Activate hybrid spherical 2x2-block V-cycle multigrid + unbisected rigid-plate coarse deflation on L4+ (2.5k+
    // cells); keep fast lightweight block-Jacobi + capped rigid-plate coarse PCG on smaller L1-L3 grids.
    // Exact central-force membrane satisfies v^T(2D - A)v >= 0 on all Galerkin levels, so rho(D^{-1}A) <= 2 and
    // omega = 0.78F is strictly SPD while doubling high-frequency smoothing per V-cycle.
    constexpr float membraneMultigridSmootherDampingFactor = 0.78F;
    const bool useMultigridPreconditioner = enableRigidPlateCoarsePreconditioner && grid.subdivisionLevel >= 4U;
    refreshCompactStiffnessAndPreconditioner(grid, cellBasalStiffnessNewtonsPerMeter,
                                             edgeSpringStiffnessNewtonsPerMeter, workspace, !useMultigridPreconditioner,
                                             workQueue);

    bool hasValidMultigrid = false;
    if (useMultigridPreconditioner) {
        const bool existingHierarchyMatches =
            workspace.hasValidMultigridHierarchy && workspace.multigridHierarchy.finestLevel.cellCount == cellCount &&
            workspace.coarseSpace.cellPlateIndices.size() == cellCount &&
            workspace.coarseSpace.chunkPlateTorqueBuffer.size() ==
                chunkCount * static_cast<std::size_t>(workspace.coarseSpace.plateCount) * 3U;
        if (rebuildPreconditioner || !existingHierarchyMatches) {
            packTangentBlockMultigridEntries(grid, workspace, workQueue);
            const sphericalMultigrid::TangentBlockMatrixView matrixView{
                .cellCount = cellCount,
                .diagonalBlocks = workspace.multigridDiagonalBlocks,
                .rowOffsets = workspace.geometry->csrRowOffsets,
                .neighborCells = workspace.geometry->csrNeighborCells,
                .offDiagonalBlocks = workspace.multigridOffDiagonalBlocks,
            };
            auto rebuiltHierarchy = sphericalMultigrid::rebuildTangentBlockMultigridHierarchy(
                matrixView, grid.subdivisionLevel, 1U, membraneMultigridSmootherDampingFactor,
                workspace.multigridHierarchy, workspace.multigridBuildScratch, workQueue);
            if (rebuiltHierarchy) {
                workspace.hasValidMultigridHierarchy = true;
                hasValidMultigrid = true;
            } else {
                workspace.hasValidMultigridHierarchy = false;
                computeBlockJacobiInverseBlocks(cellCount, workspace, workQueue);
            }
            // Pair geometric V-cycle multigrid with lightweight unbisected rigid-plate coarse deflation (<= 24 true
            // connected plates, dim <= 72): multigrid eliminates intra-plate bending while the exact algebraic coarse
            // space eliminates sharp-fault rigid-plate modes that cross coarse geometric cell boundaries.
            buildRigidPlateCoarseSpace(grid, cellBasalStiffnessNewtonsPerMeter, edgeSpringStiffnessNewtonsPerMeter,
                                       edgeDamageForCoarsePlates, workspace.coarseSpace, chunkCount, !hasValidMultigrid,
                                       hasValidMultigrid ? 24U : RigidPlateCoarseSpace::maximumCoarsePlateCount,
                                       workQueue, hasValidMultigrid, workspace.geometry->neighborIndices,
                                       workspace.geometry->edgeCellPairs);
        } else {
            hasValidMultigrid = true;
        }
    } else if (enableRigidPlateCoarsePreconditioner) {
        workspace.hasValidMultigridHierarchy = false;
        const std::uint32_t fallbackPlateCap =
            (cellCount <= 3000U) ? 32U : RigidPlateCoarseSpace::maximumCoarsePlateCount;
        const bool existingCoarseMatches =
            workspace.coarseSpace.isValid && workspace.coarseSpace.cellPlateIndices.size() == cellCount &&
            workspace.coarseSpace.chunkPlateTorqueBuffer.size() ==
                chunkCount * static_cast<std::size_t>(workspace.coarseSpace.plateCount) * 3U;
        if (rebuildPreconditioner || !existingCoarseMatches) {
            buildRigidPlateCoarseSpace(grid, cellBasalStiffnessNewtonsPerMeter, edgeSpringStiffnessNewtonsPerMeter,
                                       edgeDamageForCoarsePlates, workspace.coarseSpace, chunkCount, true,
                                       fallbackPlateCap, workQueue, false, workspace.geometry->neighborIndices,
                                       workspace.geometry->edgeCellPairs);
        }
    } else {
        workspace.hasValidMultigridHierarchy = false;
        workspace.coarseSpace.reset();
    }
    return hasValidMultigrid;
}

} // namespace derivean::simulation::columnFracture::detail
