// Cohesive matrix-free 2D-tangent two-level rigid-plate-preconditioned PCG spherical membrane equilibrium solver
// (~500 lines): solves SPD central-force elastic/viscous membrane equilibrium directly in interleaved 2D (East, North)
// tangent coordinates for exact rigid-rotation invariance, single-load neighbor gathers, branchless 6-slot L2-resident
// SpMV (32 B/link), optional rigid-plate coarse subspace preconditioning, and bitwise 1T == NT determinism.
#pragma once

#include "column-fracture/fn/RigidPlateCoarsePreconditioner.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/VoronoiGridGeometryCache.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <vector>

namespace derivean::simulation::columnFracture {

struct SymmetricBlock2x2 {
    double eastEast = 0.0;
    double eastNorth = 0.0;
    double northNorth = 0.0;
};

// Static immutable 2D-tangent link coefficients derived purely from VoronoiSphereGrid geometry.
struct StaticTangentMembraneLink {
    std::uint32_t neighborCellIndex = 0U;
    std::uint32_t edgeIndex = 0U;
    double tangentSelfEast = 0.0;
    double tangentSelfNorth = 0.0;
    double tangentNeighborEast = 0.0;
    double tangentNeighborNorth = 0.0;
};

// Cache-aligned 32-byte active link consumed inside the hot 6-slot unrolled PCG SpMV (fits in L2 on L5/L6).
struct alignas(32) ActiveTangentMembraneLink {
    double scaledTangentSelfEast = 0.0;
    double scaledTangentSelfNorth = 0.0;
    double tangentNeighborEast = 0.0;
    double tangentNeighborNorth = 0.0;
};

struct CompactMembraneGeometry {
    std::vector<StaticTangentMembraneLink> staticLinks; // size = cellCount * 6
    std::vector<std::uint32_t> neighborIndices;         // size = cellCount * 6 (slot 5 padded to self on pentagons)
};

// Thread-safe cache of immutable 2D-tangent stencils keyed on grid topology and planetary radius.
[[nodiscard]] inline std::shared_ptr<const CompactMembraneGeometry> acquireCompactMembraneGeometry(
    const world::voronoiSphere::VoronoiSphereGrid& grid) {
    return planetColumns::acquireCachedVoronoiGridGeometry<CompactMembraneGeometry>(grid, [&]() {
        auto geometry = std::make_shared<CompactMembraneGeometry>();
        const std::uint32_t cellCount = grid.totalCellCount;
        const std::size_t linkCount = static_cast<std::size_t>(cellCount) * 6U;
        geometry->staticLinks.resize(linkCount);
        geometry->neighborIndices.assign(linkCount, 0U);
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const auto& selfEast = grid.cellEastTangents[cellIndex];
            const auto& selfNorth = grid.cellNorthTangents[cellIndex];
            const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
            const std::size_t baseSlot = static_cast<std::size_t>(cellIndex) * 6U;
            for (std::uint8_t slot = 0U; slot < 6U; ++slot) {
                if (slot >= neighborCount) {
                    // Pad slot 5 on the 12 icosahedral pentagons to self with zero weights for branchless 6-slot SpMV.
                    geometry->neighborIndices[baseSlot + slot] = cellIndex;
                    geometry->staticLinks[baseSlot + slot] = StaticTangentMembraneLink{
                        .neighborCellIndex = cellIndex,
                        .edgeIndex = 0U,
                        .tangentSelfEast = 0.0,
                        .tangentSelfNorth = 0.0,
                        .tangentNeighborEast = 0.0,
                        .tangentNeighborNorth = 0.0,
                    };
                    continue;
                }
                const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                const auto& edge = grid.edges[edgeIndex];
                const bool isFirst = (edge.firstCellIndex == cellIndex);
                const std::uint32_t neighborIndex = isFirst ? edge.secondCellIndex : edge.firstCellIndex;
                const auto& tangentSelf = isFirst ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
                const auto& tangentNeighbor = isFirst ? edge.outwardTangentFromSecond : edge.outwardTangentFromFirst;
                const auto& neighborEast = grid.cellEastTangents[neighborIndex];
                const auto& neighborNorth = grid.cellNorthTangents[neighborIndex];

                geometry->neighborIndices[baseSlot + slot] = neighborIndex;
                geometry->staticLinks[baseSlot + slot] = StaticTangentMembraneLink{
                    .neighborCellIndex = neighborIndex,
                    .edgeIndex = edgeIndex,
                    .tangentSelfEast = core::computeDotProduct(tangentSelf, selfEast),
                    .tangentSelfNorth = core::computeDotProduct(tangentSelf, selfNorth),
                    .tangentNeighborEast = core::computeDotProduct(tangentNeighbor, neighborEast),
                    .tangentNeighborNorth = core::computeDotProduct(tangentNeighbor, neighborNorth),
                };
            }
        }

        return geometry;
    });
}

struct MembraneSolverWorkspace {
    std::shared_ptr<const CompactMembraneGeometry> geometry;
    std::vector<core::Vector3Double> displacementMeters;
    std::vector<core::Vector3Double> rightHandSideNewtons;
    std::vector<TangentVector2D> solution;
    std::vector<TangentVector2D> residual;
    std::vector<TangentVector2D> preconditioned;
    std::vector<TangentVector2D> search;
    std::vector<TangentVector2D> action;
    std::vector<SymmetricBlock2x2> diagonalBlocks;
    std::vector<SymmetricBlock2x2> inverseBlocks;
    std::vector<ActiveTangentMembraneLink> activeLinks; // size = cellCount * 6
    std::vector<double> chunkResidualSums;
    std::vector<double> chunkRhoSums;
    RigidPlateCoarseSpace coarseSpace;

    void initializeGeometry(const world::voronoiSphere::VoronoiSphereGrid& grid) {
        geometry = acquireCompactMembraneGeometry(grid);
        const std::uint32_t cellCount = grid.totalCellCount;
        const std::size_t chunkCount =
            planetColumns::computeDeterministicChunkCount(cellCount, planetColumns::deterministicColumnChunkSize);
        displacementMeters.assign(cellCount, core::Vector3Double{});
        rightHandSideNewtons.assign(cellCount, core::Vector3Double{});
        solution.assign(cellCount, TangentVector2D{});
        residual.assign(cellCount, TangentVector2D{});
        preconditioned.assign(cellCount, TangentVector2D{});
        search.assign(cellCount, TangentVector2D{});
        action.assign(cellCount, TangentVector2D{});
        diagonalBlocks.assign(cellCount, SymmetricBlock2x2{});
        inverseBlocks.assign(cellCount, SymmetricBlock2x2{});
        activeLinks.assign(static_cast<std::size_t>(cellCount) * 6U, ActiveTangentMembraneLink{});
        chunkResidualSums.assign(chunkCount, 0.0);
        chunkRhoSums.assign(chunkCount, 0.0);
    }
};

struct MembraneSolveReport {
    std::uint32_t iterations = 0U;
    double relativeResidual = 0.0;
};

// Exact spherical parallel-transported normal opening across Voronoi edge e = (i, j) [m].
// Positive = extension/opening; identically zero under ANY rigid-body rotation omega x n on S^2.
[[nodiscard]] inline double computeEdgeNormalOpeningMeters(
    const world::voronoiSphere::VoronoiSphereEdge& edge, const core::Vector3Double& firstDisplacementMeters,
    const core::Vector3Double& secondDisplacementMeters) noexcept {
    const double firstTowardSecond = core::computeDotProduct(firstDisplacementMeters, edge.outwardTangentFromFirst);
    const double secondTowardFirst = core::computeDotProduct(secondDisplacementMeters, edge.outwardTangentFromSecond);
    return -(firstTowardSecond + secondTowardFirst);
}

namespace detail {

inline constexpr std::size_t membraneSolverChunkSize = planetColumns::deterministicColumnChunkSize;

template <typename Callback>
inline void dispatchCellChunks(std::uint32_t cellCount, core::WorkQueue* workQueue, Callback&& callback) {
    planetColumns::dispatchDeterministicChunks(
        cellCount, membraneSolverChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            callback(chunkIndex, static_cast<std::uint32_t>(beginIndex), static_cast<std::uint32_t>(endIndex));
        });
}

[[nodiscard]] inline double sumChunkReductions(std::span<const double> chunkTotals) noexcept {
    return planetColumns::sumDeterministicChunkTotals(chunkTotals);
}

inline void refreshCompactStiffnessAndPreconditioner(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                     std::span<const double> cellBasalStiffnessNewtonsPerMeter,
                                                     std::span<const double> edgeSpringStiffnessNewtonsPerMeter,
                                                     MembraneSolverWorkspace& workspace, core::WorkQueue* workQueue) {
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

            diagonalPointer[cellIndex] = SymmetricBlock2x2{
                .eastEast = diagonalEastEast,
                .eastNorth = diagonalEastNorth,
                .northNorth = diagonalNorthNorth,
            };

            const double determinant = diagonalEastEast * diagonalNorthNorth - diagonalEastNorth * diagonalEastNorth;
            if (determinant > 1.0e-30) {
                const double inverseDeterminant = 1.0 / determinant;
                inversePointer[cellIndex] = SymmetricBlock2x2{
                    .eastEast = diagonalNorthNorth * inverseDeterminant,
                    .eastNorth = -diagonalEastNorth * inverseDeterminant,
                    .northNorth = diagonalEastEast * inverseDeterminant,
                };
            } else {
                const double fallback = diagonalEastEast > 1.0e-30 ? (1.0 / diagonalEastEast) : 0.0;
                inversePointer[cellIndex] = SymmetricBlock2x2{
                    .eastEast = fallback,
                    .eastNorth = 0.0,
                    .northNorth = fallback,
                };
            }
        }
    });
}

// Fused L2-resident branchless 6-slot 2D-tangent SPD matvec + deterministic chunked dot product (p . A p).
[[nodiscard]] inline double applyCompactTangentOperatorAndDot(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                              const MembraneSolverWorkspace& workspace,
                                                              std::span<const TangentVector2D> input,
                                                              std::span<TangentVector2D> output,
                                                              std::vector<double>& chunkSums,
                                                              core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = grid.totalCellCount;
    const auto* activeLinks = workspace.activeLinks.data();
    const auto* neighborIndices = workspace.geometry->neighborIndices.data();
    const auto* diagonalPointer = workspace.diagonalBlocks.data();
    const auto* inputPointer = input.data();
    auto* outputPointer = output.data();

    dispatchCellChunks(
        cellCount, workQueue, [&](std::size_t chunkIndex, std::uint32_t begin, std::uint32_t end) noexcept {
            world::CompensatedSum localDot{};
            for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                const auto selfVector = inputPointer[cellIndex];
                const auto diagonal = diagonalPointer[cellIndex];
                double forceEast = diagonal.eastEast * selfVector.east + diagonal.eastNorth * selfVector.north;
                double forceNorth = diagonal.eastNorth * selfVector.east + diagonal.northNorth * selfVector.north;

                const std::size_t baseSlot = static_cast<std::size_t>(cellIndex) * 6U;
                const std::uint32_t* cellNeighbors = neighborIndices + baseSlot;
                const ActiveTangentMembraneLink* cellLinks = activeLinks + baseSlot;

                for (std::uint8_t slot = 0U; slot < 6U; ++slot) {
                    const auto neighborVector = inputPointer[cellNeighbors[slot]];
                    const auto& link = cellLinks[slot];
                    const double neighborProjection = neighborVector.east * link.tangentNeighborEast +
                                                      neighborVector.north * link.tangentNeighborNorth;
                    forceEast += link.scaledTangentSelfEast * neighborProjection;
                    forceNorth += link.scaledTangentSelfNorth * neighborProjection;
                }

                outputPointer[cellIndex] = TangentVector2D{.east = forceEast, .north = forceNorth};
                world::accumulate(localDot, selfVector.east * forceEast + selfVector.north * forceNorth);
            }
            chunkSums[chunkIndex] = world::combined(localDot);
        });
    return sumChunkReductions(chunkSums);
}

} // namespace detail

// Matrix-free 2x2 tangent-block Jacobi-Preconditioned Conjugate Gradient solver for spherical lithospheric elasticity
// and thin-viscous-sheet plate balance. Executes purely in interleaved local 2D (East, North) tangent coordinates for
// cache locality, single-load neighbor gathers, and bitwise 1T == NT determinism.
[[nodiscard]] inline MembraneSolveReport solveMatrixFreeMembraneEquilibrium(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::span<const double> cellBasalStiffnessNewtonsPerMeter,
    std::span<const double> edgeSpringStiffnessNewtonsPerMeter, MembraneSolverWorkspace& workspace,
    std::uint32_t maximumIterations, double relativeTolerance, core::WorkQueue* workQueue = nullptr,
    std::span<const double> edgeDamageForCoarsePlates = {}, bool enableRigidPlateCoarsePreconditioner = true) {
    const std::uint32_t cellCount = grid.totalCellCount;
    if (cellCount == 0U) {
        return {};
    }
    const std::size_t chunkCount =
        planetColumns::computeDeterministicChunkCount(cellCount, detail::membraneSolverChunkSize);
    if (workspace.chunkResidualSums.size() != chunkCount) {
        workspace.chunkResidualSums.assign(chunkCount, 0.0);
        workspace.chunkRhoSums.assign(chunkCount, 0.0);
    }
    auto& chunkResidualSums = workspace.chunkResidualSums;
    auto& chunkRhoSums = workspace.chunkRhoSums;

    // Project 3D tangent inputs (warm-start displacement & right-hand side force) into interleaved 2D coordinates.
    detail::dispatchCellChunks(
        cellCount, workQueue, [&](std::size_t chunkIndex, std::uint32_t begin, std::uint32_t end) noexcept {
            world::CompensatedSum localNorm{};
            for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                const auto& east = grid.cellEastTangents[cellIndex];
                const auto& north = grid.cellNorthTangents[cellIndex];
                const auto& rightHandSide = workspace.rightHandSideNewtons[cellIndex];
                const double rightHandEast = core::computeDotProduct(rightHandSide, east);
                const double rightHandNorth = core::computeDotProduct(rightHandSide, north);
                workspace.residual[cellIndex] = TangentVector2D{.east = rightHandEast, .north = rightHandNorth};
                world::accumulate(localNorm, rightHandEast * rightHandEast + rightHandNorth * rightHandNorth);

                const auto& initial = workspace.displacementMeters[cellIndex];
                workspace.solution[cellIndex] = TangentVector2D{
                    .east = core::computeDotProduct(initial, east),
                    .north = core::computeDotProduct(initial, north),
                };
            }
            chunkResidualSums[chunkIndex] = world::combined(localNorm);
        });
    const double rightHandNormSquared = detail::sumChunkReductions(chunkResidualSums);
    if (!(rightHandNormSquared > 1.0e-30)) {
        std::fill(workspace.displacementMeters.begin(), workspace.displacementMeters.end(), core::Vector3Double{});
        return MembraneSolveReport{.iterations = 0U, .relativeResidual = 0.0};
    }

    detail::refreshCompactStiffnessAndPreconditioner(grid, cellBasalStiffnessNewtonsPerMeter,
                                                     edgeSpringStiffnessNewtonsPerMeter, workspace, workQueue);
    if (enableRigidPlateCoarsePreconditioner) {
        buildRigidPlateCoarseSpace(grid, cellBasalStiffnessNewtonsPerMeter, edgeSpringStiffnessNewtonsPerMeter,
                                   edgeDamageForCoarsePlates, workspace.coarseSpace, chunkCount);
    } else {
        workspace.coarseSpace.reset();
    }

    auto* solutionPointer = workspace.solution.data();
    auto* residualPointer = workspace.residual.data();
    auto* preconditionedPointer = workspace.preconditioned.data();
    auto* searchPointer = workspace.search.data();
    const auto* actionPointer = workspace.action.data();
    const auto* inversePointer = workspace.inverseBlocks.data();

    // Exact coarse rigid-plate Euler-pole initial correction eliminates global torque imbalance before PCG iteration 1.
    if (workspace.coarseSpace.isValid) {
        (void)detail::applyCompactTangentOperatorAndDot(grid, workspace, workspace.solution, workspace.action,
                                                        chunkResidualSums, workQueue);
        detail::dispatchCellChunks(
            cellCount, workQueue, [&](std::size_t, std::uint32_t begin, std::uint32_t end) noexcept {
                for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                    preconditionedPointer[cellIndex] = TangentVector2D{
                        .east = residualPointer[cellIndex].east - actionPointer[cellIndex].east,
                        .north = residualPointer[cellIndex].north - actionPointer[cellIndex].north,
                    };
                }
            });
        (void)solveCoarseRigidPlateCorrection(grid, workspace.preconditioned, workspace.coarseSpace,
                                              detail::membraneSolverChunkSize, workQueue);
        addCoarseRigidPlateProlongation(grid, workspace.coarseSpace, workspace.solution,
                                        detail::membraneSolverChunkSize, workQueue);
    }

    (void)detail::applyCompactTangentOperatorAndDot(grid, workspace, workspace.solution, workspace.action,
                                                    chunkResidualSums, workQueue);

    // Shared block-Jacobi preconditioner + residual-norm accumulator for both initial residual and PCG updates.
    const auto updateResidualAndBlockJacobi = [&](std::uint32_t cellIndex, double residualEastValue,
                                                  double residualNorthValue, world::CompensatedSum& localResidual,
                                                  world::CompensatedSum& localRho) noexcept {
        residualPointer[cellIndex] = TangentVector2D{.east = residualEastValue, .north = residualNorthValue};
        world::accumulate(localResidual,
                          residualEastValue * residualEastValue + residualNorthValue * residualNorthValue);
        const auto inverseBlock = inversePointer[cellIndex];
        const double preconditionedEastValue =
            inverseBlock.eastEast * residualEastValue + inverseBlock.eastNorth * residualNorthValue;
        const double preconditionedNorthValue =
            inverseBlock.eastNorth * residualEastValue + inverseBlock.northNorth * residualNorthValue;
        preconditionedPointer[cellIndex] = TangentVector2D{
            .east = preconditionedEastValue,
            .north = preconditionedNorthValue,
        };
        world::accumulate(localRho,
                          residualEastValue * preconditionedEastValue + residualNorthValue * preconditionedNorthValue);
    };

    // Fused initial residual + 2x2 block-Jacobi preconditioner (+ two-level rigid-plate coarse correction).
    detail::dispatchCellChunks(
        cellCount, workQueue, [&](std::size_t chunkIndex, std::uint32_t begin, std::uint32_t end) noexcept {
            world::CompensatedSum localResidual{};
            world::CompensatedSum localRho{};
            for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                updateResidualAndBlockJacobi(cellIndex, residualPointer[cellIndex].east - actionPointer[cellIndex].east,
                                             residualPointer[cellIndex].north - actionPointer[cellIndex].north,
                                             localResidual, localRho);
            }
            chunkResidualSums[chunkIndex] = world::combined(localResidual);
            chunkRhoSums[chunkIndex] = world::combined(localRho);
        });

    double residualNormSquared = detail::sumChunkReductions(chunkResidualSums);
    const double toleranceSquared = relativeTolerance * relativeTolerance * rightHandNormSquared;
    std::uint32_t completedIterations = 0U;

    if (residualNormSquared > toleranceSquared) {
        double rhoCurrent = detail::sumChunkReductions(chunkRhoSums);
        if (workspace.coarseSpace.isValid) {
            rhoCurrent += solveCoarseRigidPlateCorrection(grid, workspace.residual, workspace.coarseSpace,
                                                          detail::membraneSolverChunkSize, workQueue);
            addCoarseRigidPlateProlongation(grid, workspace.coarseSpace, workspace.preconditioned,
                                            detail::membraneSolverChunkSize, workQueue);
        }
        detail::dispatchCellChunks(cellCount, workQueue,
                                   [&](std::size_t, std::uint32_t begin, std::uint32_t end) noexcept {
                                       for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                                           searchPointer[cellIndex] = preconditionedPointer[cellIndex];
                                       }
                                   });
        for (std::uint32_t iteration = 0U; iteration < maximumIterations; ++iteration) {
            if (!(rhoCurrent > 1.0e-60)) {
                break;
            }
            const double denominator = detail::applyCompactTangentOperatorAndDot(
                grid, workspace, workspace.search, workspace.action, chunkResidualSums, workQueue);
            if (!(denominator > 1.0e-60)) {
                break;
            }
            const double stepAlpha = rhoCurrent / denominator;

            detail::dispatchCellChunks(
                cellCount, workQueue, [&](std::size_t chunkIndex, std::uint32_t begin, std::uint32_t end) noexcept {
                    world::CompensatedSum localResidual{};
                    world::CompensatedSum localRho{};
                    for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                        const auto searchVector = searchPointer[cellIndex];
                        const auto actionVector = actionPointer[cellIndex];
                        solutionPointer[cellIndex].east += searchVector.east * stepAlpha;
                        solutionPointer[cellIndex].north += searchVector.north * stepAlpha;
                        updateResidualAndBlockJacobi(
                            cellIndex, residualPointer[cellIndex].east - actionVector.east * stepAlpha,
                            residualPointer[cellIndex].north - actionVector.north * stepAlpha, localResidual, localRho);
                    }
                    chunkResidualSums[chunkIndex] = world::combined(localResidual);
                    chunkRhoSums[chunkIndex] = world::combined(localRho);
                });
            completedIterations = iteration + 1U;

            residualNormSquared = detail::sumChunkReductions(chunkResidualSums);
            if (residualNormSquared <= toleranceSquared) {
                break;
            }
            double rhoNext = detail::sumChunkReductions(chunkRhoSums);
            if (workspace.coarseSpace.isValid) {
                rhoNext += solveCoarseRigidPlateCorrection(grid, workspace.residual, workspace.coarseSpace,
                                                           detail::membraneSolverChunkSize, workQueue);
                addCoarseRigidPlateProlongation(grid, workspace.coarseSpace, workspace.preconditioned,
                                                detail::membraneSolverChunkSize, workQueue);
            }
            const double beta = rhoNext / rhoCurrent;
            rhoCurrent = rhoNext;

            detail::dispatchCellChunks(
                cellCount, workQueue, [&](std::size_t, std::uint32_t begin, std::uint32_t end) noexcept {
                    for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                        searchPointer[cellIndex].east =
                            preconditionedPointer[cellIndex].east + searchPointer[cellIndex].east * beta;
                        searchPointer[cellIndex].north =
                            preconditionedPointer[cellIndex].north + searchPointer[cellIndex].north * beta;
                    }
                });
        }
    }

    // Reconstruct exact 3D tangent displacement/velocity vectors from converged 2D (East, North) coordinates.
    detail::dispatchCellChunks(cellCount, workQueue, [&](std::size_t, std::uint32_t begin, std::uint32_t end) noexcept {
        for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
            const auto& east = grid.cellEastTangents[cellIndex];
            const auto& north = grid.cellNorthTangents[cellIndex];
            const auto solvedVector = solutionPointer[cellIndex];
            workspace.displacementMeters[cellIndex] = core::Vector3Double{
                east.coordinateX * solvedVector.east + north.coordinateX * solvedVector.north,
                east.coordinateY * solvedVector.east + north.coordinateY * solvedVector.north,
                east.coordinateZ * solvedVector.east + north.coordinateZ * solvedVector.north,
            };
        }
    });

    return MembraneSolveReport{
        .iterations = completedIterations,
        .relativeResidual = std::sqrt(residualNormSquared / rightHandNormSquared),
    };
}

} // namespace derivean::simulation::columnFracture
