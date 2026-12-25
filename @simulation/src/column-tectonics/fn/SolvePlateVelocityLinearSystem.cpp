#include "column-tectonics/fn/PlateVelocitySolverStages.hpp"

#include "column-fracture/fn/MatrixFreeMembraneSolver.hpp"
#include "column-fracture/fn/MembraneSolverOperators.hpp"
#include "column-fracture/fn/RigidPlateMultigrid.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::simulation::columnTectonics::detail {
namespace {

[[nodiscard]] bool shouldUseLevelFourRigidPlateMultigrid(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                         std::span<const double> edgeEffectiveYieldFraction) noexcept {
    const std::size_t edgeCount = grid.edges.size();
    if (grid.subdivisionLevel != 4U || edgeCount == 0U || edgeEffectiveYieldFraction.size() != edgeCount) {
        return false;
    }
    std::size_t fracturedEdgeCount = 0U;
    for (const double yieldFraction : edgeEffectiveYieldFraction) {
        if (yieldFraction >= 0.35) {
            ++fracturedEdgeCount;
        }
    }
    return fracturedEdgeCount * 50U >= edgeCount;
}

[[nodiscard]] double projectPlateInputsToTangentBasis(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                      columnFracture::MembraneSolverWorkspace& membraneWorkspace,
                                                      core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = grid.totalCellCount;
    const std::size_t chunkSize = columnFracture::detail::computeMembraneSolverChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    if (membraneWorkspace.chunkResidualSums.size() != chunkCount) {
        membraneWorkspace.chunkResidualSums.assign(chunkCount, 0.0);
        membraneWorkspace.chunkRhoSums.assign(chunkCount, 0.0);
        membraneWorkspace.chunkMaximumAbsoluteResidual.assign(chunkCount, 0.0);
    }

    const auto* eastTangents = grid.cellEastTangents.data();
    const auto* northTangents = grid.cellNorthTangents.data();
    const auto* forceVectors = membraneWorkspace.rightHandSideNewtons.data();
    const auto* initialVectors = membraneWorkspace.displacementMeters.data();
    auto* residualTangent = membraneWorkspace.residual.data();
    auto* solutionTangent = membraneWorkspace.solution.data();

    columnFracture::detail::dispatchCellChunks(
        cellCount, workQueue, [&](std::size_t chunkIndex, std::uint32_t beginCell, std::uint32_t endCell) noexcept {
            world::CompensatedSum chunkNormSquared{};
            for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const auto& east = eastTangents[cellIndex];
                const auto& north = northTangents[cellIndex];
                const auto& force = forceVectors[cellIndex];
                const double forceEast = core::computeDotProduct(force, east);
                const double forceNorth = core::computeDotProduct(force, north);
                residualTangent[cellIndex] = columnFracture::TangentVector2D{.east = forceEast, .north = forceNorth};
                world::accumulate(chunkNormSquared, forceEast * forceEast + forceNorth * forceNorth);

                const auto& initialVelocity = initialVectors[cellIndex];
                solutionTangent[cellIndex] = columnFracture::TangentVector2D{
                    .east = core::computeDotProduct(initialVelocity, east),
                    .north = core::computeDotProduct(initialVelocity, north),
                };
            }
            membraneWorkspace.chunkResidualSums[chunkIndex] = world::combined(chunkNormSquared);
        });
    return columnFracture::detail::sumChunkReductions(membraneWorkspace.chunkResidualSums);
}

void reconstructWorldVelocitiesFromTangentBasis(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                columnFracture::MembraneSolverWorkspace& membraneWorkspace,
                                                core::WorkQueue* workQueue) {
    const auto* eastTangents = grid.cellEastTangents.data();
    const auto* northTangents = grid.cellNorthTangents.data();
    const auto* solutionTangent = membraneWorkspace.solution.data();
    auto* worldVelocities = membraneWorkspace.displacementMeters.data();

    columnFracture::detail::dispatchCellChunks(
        grid.totalCellCount, workQueue, [&](std::size_t, std::uint32_t beginCell, std::uint32_t endCell) noexcept {
            for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const auto& east = eastTangents[cellIndex];
                const auto& north = northTangents[cellIndex];
                const auto tangentVelocity = solutionTangent[cellIndex];
                worldVelocities[cellIndex] = core::Vector3Double{
                    east.coordinateX * tangentVelocity.east + north.coordinateX * tangentVelocity.north,
                    east.coordinateY * tangentVelocity.east + north.coordinateY * tangentVelocity.north,
                    east.coordinateZ * tangentVelocity.east + north.coordinateZ * tangentVelocity.north,
                };
            }
        });
}

[[nodiscard]] bool prepareLevelFourRigidPlateHierarchy(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                       bool shouldRefreshPreconditioner, bool shouldRebuildTopology,
                                                       PlateVelocityWorkspace& workspace,
                                                       core::WorkQueue* linearSolverWorkQueue) {
    auto& membraneWorkspace = workspace.membraneWorkspace;
    columnFracture::detail::refreshCompactStiffnessAndPreconditioner(grid, workspace.cellTotalDragStiffness,
                                                                     workspace.edgeViscousStiffness, membraneWorkspace,
                                                                     true, linearSolverWorkQueue);
    membraneWorkspace.hasValidMultigridHierarchy = false;
    membraneWorkspace.coarseSpace.isValid = false;

    auto& hierarchy = membraneWorkspace.rigidPlateMultigridHierarchy;
    auto& multigridWorkspace = membraneWorkspace.rigidPlateMultigridWorkspace;
    if (shouldRebuildTopology) {
        hierarchy.reset();
    }
    const bool hasMatchingHierarchy = hierarchy.isValid && hierarchy.fineCellCount == grid.totalCellCount;
    if (!hasMatchingHierarchy) {
        return columnFracture::buildRigidPlateMultigridHierarchy(
            grid, membraneWorkspace, workspace.cellTotalDragStiffness, workspace.edgeViscousStiffness, hierarchy,
            multigridWorkspace, linearSolverWorkQueue);
    }
    if (!shouldRefreshPreconditioner) {
        return true;
    }
    if (columnFracture::refreshRigidPlateMultigridValues(grid, membraneWorkspace, workspace.cellTotalDragStiffness,
                                                         workspace.edgeViscousStiffness, hierarchy, multigridWorkspace,
                                                         linearSolverWorkQueue)) {
        return true;
    }
    return columnFracture::buildRigidPlateMultigridHierarchy(grid, membraneWorkspace, workspace.cellTotalDragStiffness,
                                                             workspace.edgeViscousStiffness, hierarchy,
                                                             multigridWorkspace, linearSolverWorkQueue);
}

} // namespace

columnFracture::MembraneSolveReport solvePlateVelocityLinearSystem(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::uint32_t maximumIterations, double relativeTolerance,
    bool shouldRefreshPreconditioner, bool shouldRebuildTopology, PlateVelocityWorkspace& workspace,
    core::WorkQueue* linearSolverWorkQueue) {
    auto& membraneWorkspace = workspace.membraneWorkspace;
    if (grid.totalCellCount == 0U) {
        return {};
    }
    // Activate the 3-DOF strength-aware rigid-plate algebraic multigrid preconditioner on fractured L4 meshes as well
    // as L5+: fault-crossing modes cut L4 linear iterations from ~35-42 (geometric tangent-block MG) to ~12-16 (FPCG)
    // with exact matrix-free operator convergence and 1T == NT bitwise parity.
    if (shouldUseLevelFourRigidPlateMultigrid(grid, workspace.edgeEffectiveYieldFraction)) {
        membraneWorkspace.ensureGeometry(grid);
        const double rightHandSideNormSquared =
            projectPlateInputsToTangentBasis(grid, membraneWorkspace, linearSolverWorkQueue);
        if (!(rightHandSideNormSquared > 1.0e-30)) {
            if (shouldRebuildTopology) {
                membraneWorkspace.hasValidMultigridHierarchy = false;
                membraneWorkspace.coarseSpace.reset();
                membraneWorkspace.rigidPlateMultigridHierarchy.reset();
                membraneWorkspace.useRigidPlateMultigrid = false;
            }
            std::fill(membraneWorkspace.displacementMeters.begin(), membraneWorkspace.displacementMeters.end(),
                      core::Vector3Double{});
            return columnFracture::MembraneSolveReport{.iterations = 0U, .relativeResidual = 0.0};
        }
        if (prepareLevelFourRigidPlateHierarchy(grid, shouldRefreshPreconditioner, shouldRebuildTopology, workspace,
                                                linearSolverWorkQueue)) {
            membraneWorkspace.useRigidPlateMultigrid = true;
            const auto flexibleReport = columnFracture::detail::solveFlexibleMembraneWithRigidPlateMultigrid(
                grid, maximumIterations, relativeTolerance, rightHandSideNormSquared, membraneWorkspace,
                linearSolverWorkQueue);
            reconstructWorldVelocitiesFromTangentBasis(grid, membraneWorkspace, linearSolverWorkQueue);
            return flexibleReport;
        }
        membraneWorkspace.useRigidPlateMultigrid = false;
        membraneWorkspace.rigidPlateMultigridHierarchy.reset();
    } else if (grid.subdivisionLevel == 4U && membraneWorkspace.useRigidPlateMultigrid) {
        membraneWorkspace.useRigidPlateMultigrid = false;
        membraneWorkspace.rigidPlateMultigridHierarchy.reset();
    }

    return columnFracture::solveMatrixFreeMembraneEquilibrium(
        grid, workspace.cellTotalDragStiffness, workspace.edgeViscousStiffness, membraneWorkspace, maximumIterations,
        relativeTolerance, linearSolverWorkQueue, workspace.edgeEffectiveYieldFraction, true,
        shouldRefreshPreconditioner, shouldRebuildTopology);
}

} // namespace derivean::simulation::columnTectonics::detail
