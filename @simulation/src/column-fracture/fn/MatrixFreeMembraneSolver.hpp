// Cohesive matrix-free 2D-tangent hybrid multigrid + rigid-plate PCG spherical membrane equilibrium solver
// (~907 lines): solves SPD central-force elastic/viscous membrane equilibrium directly in interleaved 2D (East, North)
// tangent coordinates for exact rigid-rotation invariance, single-load neighbor gathers, branchless 6-slot L2-resident
// SpMV (32 B/link), additive spherical 2x2-block V-cycle multigrid + compact rigid-plate Euler-pole coarse deflation
// on L5+, fused 3-barrier block-Jacobi + coarse PCG fallback on L1-L4, and bitwise 1T == NT determinism.
#pragma once

#include "column-fracture/fn/RigidPlateCoarsePreconditioner.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/VoronoiGridGeometryCache.hpp"
#include "spherical-multigrid/fn/BuildTangentBlockMultigrid.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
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

// Interleaved single-precision tangent frame (24 B/cell vs 48 B/cell across two separate double arrays) for the
// strictly symmetric SPD rigid-plate coarse operator Z_f A_c^{-1} Z_f^T, halving DRAM traffic inside hot PCG loops.
struct CompactCoarseTangentFrame {
    float eastX = 0.0F;
    float eastY = 0.0F;
    float eastZ = 0.0F;
    float northX = 0.0F;
    float northY = 0.0F;
    float northZ = 0.0F;
};

struct CompactMembraneGeometry {
    std::vector<StaticTangentMembraneLink> staticLinks; // size = cellCount * 6
    std::vector<std::uint32_t> neighborIndices;         // size = cellCount * 6 (slot 5 padded to self on pentagons)
    std::vector<std::array<std::uint32_t, 2U>>
        edgeCellPairs; // compact 8 B/edge endpoints for L2-resident BFS/coarse build
    std::vector<CompactCoarseTangentFrame>
        coarseTangentFrames; // compact 24 B/cell interleaved east/north for Z_f & Z_f^T
    // Immutable CSR topology for spherical 2x2 tangent-block multigrid preconditioning (built once per grid).
    std::vector<std::size_t> csrRowOffsets;
    std::vector<std::uint32_t> csrNeighborCells;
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
        geometry->edgeCellPairs.resize(grid.edges.size());
        geometry->coarseTangentFrames.resize(cellCount);
        for (std::size_t edgeIndex = 0U; edgeIndex < grid.edges.size(); ++edgeIndex) {
            geometry->edgeCellPairs[edgeIndex] = {grid.edges[edgeIndex].firstCellIndex,
                                                  grid.edges[edgeIndex].secondCellIndex};
        }
        geometry->csrRowOffsets.resize(static_cast<std::size_t>(cellCount) + 1U, 0U);
        geometry->csrNeighborCells.reserve(linkCount);
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const auto& selfEast = grid.cellEastTangents[cellIndex];
            const auto& selfNorth = grid.cellNorthTangents[cellIndex];
            geometry->coarseTangentFrames[cellIndex] = CompactCoarseTangentFrame{
                .eastX = static_cast<float>(selfEast.coordinateX),
                .eastY = static_cast<float>(selfEast.coordinateY),
                .eastZ = static_cast<float>(selfEast.coordinateZ),
                .northX = static_cast<float>(selfNorth.coordinateX),
                .northY = static_cast<float>(selfNorth.coordinateY),
                .northZ = static_cast<float>(selfNorth.coordinateZ),
            };
            const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
            const std::size_t baseSlot = static_cast<std::size_t>(cellIndex) * 6U;
            geometry->csrRowOffsets[cellIndex] = geometry->csrNeighborCells.size();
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
                geometry->csrNeighborCells.push_back(neighborIndex);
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
        geometry->csrRowOffsets[cellCount] = geometry->csrNeighborCells.size();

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
    std::vector<double> chunkMaximumAbsoluteResidual;
    RigidPlateCoarseSpace coarseSpace;
    std::vector<sphericalMultigrid::Block2x2> multigridDiagonalBlocks;
    std::vector<sphericalMultigrid::Block2x2> multigridOffDiagonalBlocks;
    sphericalMultigrid::TangentBlockMultigridHierarchy multigridHierarchy;
    sphericalMultigrid::TangentBlockMultigridBuildScratch multigridBuildScratch;
    sphericalMultigrid::TangentBlockMultigridWorkspace multigridWorkspace;
    std::vector<double> multigridChunkRhoSums;
    bool hasValidMultigridHierarchy = false;

    void ensureGeometry(const world::voronoiSphere::VoronoiSphereGrid& grid) {
        geometry = acquireCompactMembraneGeometry(grid);
        const std::uint32_t cellCount = grid.totalCellCount;
        const std::size_t linkCount = static_cast<std::size_t>(cellCount) * 6U;
        const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
        const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
        if (displacementMeters.size() != cellCount) {
            displacementMeters.resize(cellCount);
            rightHandSideNewtons.resize(cellCount);
            solution.resize(cellCount);
            residual.resize(cellCount);
            preconditioned.resize(cellCount);
            search.resize(cellCount);
            action.resize(cellCount);
            diagonalBlocks.resize(cellCount);
            inverseBlocks.resize(cellCount);
            activeLinks.resize(linkCount);
        }
        if (chunkResidualSums.size() != chunkCount) {
            chunkResidualSums.resize(chunkCount);
            chunkRhoSums.resize(chunkCount);
            chunkMaximumAbsoluteResidual.resize(chunkCount);
        }
    }

    void initializeGeometry(const world::voronoiSphere::VoronoiSphereGrid& grid) {
        geometry = acquireCompactMembraneGeometry(grid);
        const std::uint32_t cellCount = grid.totalCellCount;
        const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
        const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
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
        chunkMaximumAbsoluteResidual.assign(chunkCount, 0.0);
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

// Deterministic cell-count-only chunk size: 1281 on L6+ (32 balanced chunks on 40,962 cells = 2 exact 16-core waves)
// and 512 on L4/L5 while preserving exact 1T == NT bitwise parity.
[[nodiscard]] inline constexpr std::size_t computeMembraneSolverChunkSize(std::uint32_t cellCount) noexcept {
    return planetColumns::chooseDeterministicColumnChunkSize(cellCount);
}

inline constexpr std::size_t membraneSolverChunkSize = 2048U;

template <typename Callback>
inline void dispatchCellChunks(std::uint32_t cellCount, core::WorkQueue* workQueue, Callback&& callback) {
    planetColumns::dispatchDeterministicChunks(
        cellCount, computeMembraneSolverChunkSize(cellCount), workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            callback(chunkIndex, static_cast<std::uint32_t>(beginIndex), static_cast<std::uint32_t>(endIndex));
        });
}

[[nodiscard]] inline double sumChunkReductions(std::span<const double> chunkTotals) noexcept {
    return planetColumns::sumDeterministicChunkTotals(chunkTotals);
}

inline void computeBlockJacobiInverseBlocks(std::uint32_t cellCount, MembraneSolverWorkspace& workspace,
                                            core::WorkQueue* workQueue) {
    const auto* diagonalPointer = workspace.diagonalBlocks.data();
    auto* inversePointer = workspace.inverseBlocks.data();
    dispatchCellChunks(cellCount, workQueue, [&](std::size_t, std::uint32_t begin, std::uint32_t end) noexcept {
        for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
            const auto diagonal = diagonalPointer[cellIndex];
            const double determinant =
                diagonal.eastEast * diagonal.northNorth - diagonal.eastNorth * diagonal.eastNorth;
            if (determinant > 1.0e-30) {
                const double inverseDeterminant = 1.0 / determinant;
                inversePointer[cellIndex] = SymmetricBlock2x2{
                    .eastEast = diagonal.northNorth * inverseDeterminant,
                    .eastNorth = -diagonal.eastNorth * inverseDeterminant,
                    .northNorth = diagonal.eastEast * inverseDeterminant,
                };
            } else {
                const double fallback = diagonal.eastEast > 1.0e-30 ? (1.0 / diagonal.eastEast) : 0.0;
                inversePointer[cellIndex] = SymmetricBlock2x2{
                    .eastEast = fallback,
                    .eastNorth = 0.0,
                    .northNorth = fallback,
                };
            }
        }
    });
}

inline void refreshCompactStiffnessAndPreconditioner(const world::voronoiSphere::VoronoiSphereGrid& grid,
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

            diagonalPointer[cellIndex] = SymmetricBlock2x2{
                .eastEast = diagonalEastEast,
                .eastNorth = diagonalEastNorth,
                .northNorth = diagonalNorthNorth,
            };

            if (computeInverseBlocks) {
                const double determinant =
                    diagonalEastEast * diagonalNorthNorth - diagonalEastNorth * diagonalEastNorth;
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

inline void packTangentBlockMultigridEntries(const world::voronoiSphere::VoronoiSphereGrid& grid,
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

} // namespace detail

// Matrix-free 2x2 tangent-block hybrid multigrid + rigid-plate PCG solver for spherical lithospheric elasticity and
// thin-viscous-sheet plate balance. Executes purely in interleaved local 2D (East, North) tangent coordinates for cache
// locality, single-load neighbor gathers, and bitwise 1T == NT determinism.
[[nodiscard]] inline MembraneSolveReport solveMatrixFreeMembraneEquilibrium(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::span<const double> cellBasalStiffnessNewtonsPerMeter,
    std::span<const double> edgeSpringStiffnessNewtonsPerMeter, MembraneSolverWorkspace& workspace,
    std::uint32_t maximumIterations, double relativeTolerance, core::WorkQueue* workQueue = nullptr,
    std::span<const double> edgeDamageForCoarsePlates = {}, bool enableRigidPlateCoarsePreconditioner = true,
    bool rebuildPreconditioner = true) {
    const std::uint32_t cellCount = grid.totalCellCount;
    if (cellCount == 0U) {
        return {};
    }
    const std::size_t solverChunkSize = detail::computeMembraneSolverChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, solverChunkSize);
    if (workspace.chunkResidualSums.size() != chunkCount) {
        workspace.chunkResidualSums.assign(chunkCount, 0.0);
        workspace.chunkRhoSums.assign(chunkCount, 0.0);
        workspace.chunkMaximumAbsoluteResidual.assign(chunkCount, 0.0);
    }
    auto& chunkResidualSums = workspace.chunkResidualSums;
    auto& chunkRhoSums = workspace.chunkRhoSums;
    auto& chunkMaximumAbsoluteResidual = workspace.chunkMaximumAbsoluteResidual;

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

    // Activate hybrid spherical 2x2-block V-cycle multigrid + unbisected rigid-plate coarse deflation on L5+ (10k+
    // cells); keep fast lightweight block-Jacobi + capped rigid-plate coarse PCG on smaller L1-L4 grids.
    // Exact central-force membrane satisfies v^T(2D - A)v >= 0 on all Galerkin levels, so rho(D^{-1}A) <= 2 and
    // omega = 0.78F is strictly SPD while doubling high-frequency smoothing per V-cycle.
    constexpr float membraneMultigridSmootherDampingFactor = 0.78F;
    const bool useMultigridPreconditioner = enableRigidPlateCoarsePreconditioner && grid.subdivisionLevel >= 5U;
    detail::refreshCompactStiffnessAndPreconditioner(grid, cellBasalStiffnessNewtonsPerMeter,
                                                     edgeSpringStiffnessNewtonsPerMeter, workspace,
                                                     !useMultigridPreconditioner, workQueue);

    bool hasValidMultigrid = false;
    if (useMultigridPreconditioner) {
        const bool existingHierarchyMatches =
            workspace.hasValidMultigridHierarchy && workspace.multigridHierarchy.finestLevel.cellCount == cellCount &&
            workspace.coarseSpace.cellPlateIndices.size() == cellCount &&
            workspace.coarseSpace.chunkPlateTorqueBuffer.size() ==
                chunkCount * static_cast<std::size_t>(workspace.coarseSpace.plateCount) * 3U;
        if (rebuildPreconditioner || !existingHierarchyMatches) {
            detail::packTangentBlockMultigridEntries(grid, workspace, workQueue);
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
                detail::computeBlockJacobiInverseBlocks(cellCount, workspace, workQueue);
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

    auto* solutionPointer = workspace.solution.data();
    auto* residualPointer = workspace.residual.data();
    auto* preconditionedPointer = workspace.preconditioned.data();
    auto* searchPointer = workspace.search.data();
    const auto* actionPointer = workspace.action.data();
    const auto* inversePointer = workspace.inverseBlocks.data();
    const auto* coarseFramePointer = workspace.geometry->coarseTangentFrames.data();
    const bool useCoarseSpace = workspace.coarseSpace.isValid;
    const std::size_t coarseDimension =
        useCoarseSpace ? static_cast<std::size_t>(workspace.coarseSpace.plateCount) * 3U : 0U;
    const std::int32_t* platePointer = useCoarseSpace ? workspace.coarseSpace.cellPlateIndices.data() : nullptr;
    double* chunkTorqueBufferPointer = useCoarseSpace ? workspace.coarseSpace.chunkPlateTorqueBuffer.data() : nullptr;
    const double* coarseEulerPointer = useCoarseSpace ? workspace.coarseSpace.coarseEulerVector.data() : nullptr;

    // Exact coarse rigid-plate Euler-pole initial correction eliminates global torque imbalance before PCG iteration 1.
    if (useCoarseSpace) {
        (void)detail::applyCompactTangentOperatorAndDot(grid, workspace, workspace.solution, workspace.action,
                                                        chunkResidualSums, workQueue);
        detail::dispatchCellChunks(
            cellCount, workQueue, [&](std::size_t chunkIndex, std::uint32_t begin, std::uint32_t end) noexcept {
                double* localTorque = chunkTorqueBufferPointer + chunkIndex * coarseDimension;
                std::fill(localTorque, localTorque + coarseDimension, 0.0);
                for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                    const std::int32_t plateIndex = platePointer[cellIndex];
                    if (plateIndex < 0) {
                        continue;
                    }
                    const double residualEast = residualPointer[cellIndex].east - actionPointer[cellIndex].east;
                    const double residualNorth = residualPointer[cellIndex].north - actionPointer[cellIndex].north;
                    const auto& frame = coarseFramePointer[cellIndex];
                    const std::size_t offset = static_cast<std::size_t>(plateIndex) * 3U;
                    localTorque[offset + 0U] += residualEast * static_cast<double>(frame.northX) -
                                                residualNorth * static_cast<double>(frame.eastX);
                    localTorque[offset + 1U] += residualEast * static_cast<double>(frame.northY) -
                                                residualNorth * static_cast<double>(frame.eastY);
                    localTorque[offset + 2U] += residualEast * static_cast<double>(frame.northZ) -
                                                residualNorth * static_cast<double>(frame.eastZ);
                }
            });
        (void)finalizeCoarseRigidPlateCorrectionFromChunks(workspace.coarseSpace, chunkCount);
        addCoarseRigidPlateProlongation(grid, workspace.coarseSpace, workspace.solution, solverChunkSize, workQueue);
    }

    (void)detail::applyCompactTangentOperatorAndDot(grid, workspace, workspace.solution, workspace.action,
                                                    chunkResidualSums, workQueue);

    // Shared block-Jacobi preconditioner + residual-norm + optional fused coarse torque accumulator.
    const auto updateResidualBlockJacobiAndCoarseTorque =
        [&](std::uint32_t cellIndex, double residualEastValue, double residualNorthValue,
            world::CompensatedSum& localResidual, world::CompensatedSum& localRho, double* localTorque) noexcept {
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
            world::accumulate(localRho, residualEastValue * preconditionedEastValue +
                                            residualNorthValue * preconditionedNorthValue);
            if (localTorque != nullptr) {
                const std::int32_t plateIndex = platePointer[cellIndex];
                if (plateIndex >= 0) {
                    const auto& frame = coarseFramePointer[cellIndex];
                    const std::size_t offset = static_cast<std::size_t>(plateIndex) * 3U;
                    localTorque[offset + 0U] += residualEastValue * static_cast<double>(frame.northX) -
                                                residualNorthValue * static_cast<double>(frame.eastX);
                    localTorque[offset + 1U] += residualEastValue * static_cast<double>(frame.northY) -
                                                residualNorthValue * static_cast<double>(frame.eastY);
                    localTorque[offset + 2U] += residualEastValue * static_cast<double>(frame.northZ) -
                                                residualNorthValue * static_cast<double>(frame.eastZ);
                }
            }
        };

    static_assert(sizeof(TangentVector2D) == 2U * sizeof(double));
    const sphericalMultigrid::TangentBlockMatrixView multigridMatrixView{
        .cellCount = cellCount,
        .diagonalBlocks = workspace.multigridDiagonalBlocks,
        .rowOffsets = workspace.geometry->csrRowOffsets,
        .neighborCells = workspace.geometry->csrNeighborCells,
        .offDiagonalBlocks = workspace.multigridOffDiagonalBlocks,
    };
    const std::span<const double> residualScalars(reinterpret_cast<const double*>(residualPointer),
                                                  static_cast<std::size_t>(cellCount) * 2U);
    const std::span<double> preconditionedScalars(reinterpret_cast<double*>(preconditionedPointer),
                                                  static_cast<std::size_t>(cellCount) * 2U);

    // Fused initial residual + (optional 2x2 block-Jacobi) + coarse torque restriction Z^T r_0.
    detail::dispatchCellChunks(
        cellCount, workQueue, [&](std::size_t chunkIndex, std::uint32_t begin, std::uint32_t end) noexcept {
            world::CompensatedSum localResidual{};
            world::CompensatedSum localRho{};
            double* localTorque = useCoarseSpace ? (chunkTorqueBufferPointer + chunkIndex * coarseDimension) : nullptr;
            if (localTorque != nullptr) {
                std::fill(localTorque, localTorque + coarseDimension, 0.0);
            }
            if (hasValidMultigrid) {
                double localMaximumAbsolute = 0.0;
                for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                    const double residualEast = residualPointer[cellIndex].east - actionPointer[cellIndex].east;
                    const double residualNorth = residualPointer[cellIndex].north - actionPointer[cellIndex].north;
                    residualPointer[cellIndex] = TangentVector2D{.east = residualEast, .north = residualNorth};
                    world::accumulate(localResidual, residualEast * residualEast + residualNorth * residualNorth);
                    localMaximumAbsolute =
                        std::max(localMaximumAbsolute, std::max(std::abs(residualEast), std::abs(residualNorth)));
                    if (localTorque != nullptr) {
                        const std::int32_t plateIndex = platePointer[cellIndex];
                        if (plateIndex >= 0) {
                            const auto& frame = coarseFramePointer[cellIndex];
                            const std::size_t offset = static_cast<std::size_t>(plateIndex) * 3U;
                            localTorque[offset + 0U] += residualEast * static_cast<double>(frame.northX) -
                                                        residualNorth * static_cast<double>(frame.eastX);
                            localTorque[offset + 1U] += residualEast * static_cast<double>(frame.northY) -
                                                        residualNorth * static_cast<double>(frame.eastY);
                            localTorque[offset + 2U] += residualEast * static_cast<double>(frame.northZ) -
                                                        residualNorth * static_cast<double>(frame.eastZ);
                        }
                    }
                }
                chunkMaximumAbsoluteResidual[chunkIndex] = localMaximumAbsolute;
            } else {
                for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                    updateResidualBlockJacobiAndCoarseTorque(
                        cellIndex, residualPointer[cellIndex].east - actionPointer[cellIndex].east,
                        residualPointer[cellIndex].north - actionPointer[cellIndex].north, localResidual, localRho,
                        localTorque);
                }
                chunkRhoSums[chunkIndex] = world::combined(localRho);
            }
            chunkResidualSums[chunkIndex] = world::combined(localResidual);
        });

    double residualNormSquared = detail::sumChunkReductions(chunkResidualSums);
    const double toleranceSquared = relativeTolerance * relativeTolerance * rightHandNormSquared;
    std::uint32_t completedIterations = 0U;

    if (residualNormSquared > toleranceSquared) {
        double rhoCurrent = 0.0;
        if (hasValidMultigrid) {
            double maximumAbsoluteResidual = 0.0;
            for (const double value : chunkMaximumAbsoluteResidual) {
                maximumAbsoluteResidual = std::max(maximumAbsoluteResidual, value);
            }
            sphericalMultigrid::applyTangentBlockMultigridPreconditioner(
                multigridMatrixView, workspace.multigridHierarchy, residualScalars, preconditionedScalars,
                workspace.multigridWorkspace, workQueue, maximumAbsoluteResidual, residualScalars,
                &workspace.multigridChunkRhoSums);
            const double coarseRho =
                useCoarseSpace ? finalizeCoarseRigidPlateCorrectionFromChunks(workspace.coarseSpace, chunkCount) : 0.0;
            rhoCurrent = detail::sumChunkReductions(workspace.multigridChunkRhoSums) + coarseRho;
            detail::dispatchCellChunks(
                cellCount, workQueue, [&](std::size_t, std::uint32_t begin, std::uint32_t end) noexcept {
                    for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                        double preconditionedEast = preconditionedPointer[cellIndex].east;
                        double preconditionedNorth = preconditionedPointer[cellIndex].north;
                        if (useCoarseSpace) {
                            const std::int32_t plateIndex = platePointer[cellIndex];
                            if (plateIndex >= 0) {
                                const std::size_t offset = static_cast<std::size_t>(plateIndex) * 3U;
                                const double omegaX = coarseEulerPointer[offset + 0U];
                                const double omegaY = coarseEulerPointer[offset + 1U];
                                const double omegaZ = coarseEulerPointer[offset + 2U];
                                const auto& frame = coarseFramePointer[cellIndex];
                                preconditionedEast += omegaX * static_cast<double>(frame.northX) +
                                                      omegaY * static_cast<double>(frame.northY) +
                                                      omegaZ * static_cast<double>(frame.northZ);
                                preconditionedNorth -= omegaX * static_cast<double>(frame.eastX) +
                                                       omegaY * static_cast<double>(frame.eastY) +
                                                       omegaZ * static_cast<double>(frame.eastZ);
                            }
                        }
                        searchPointer[cellIndex] =
                            TangentVector2D{.east = preconditionedEast, .north = preconditionedNorth};
                    }
                });
        } else {
            rhoCurrent = detail::sumChunkReductions(chunkRhoSums);
            if (useCoarseSpace) {
                rhoCurrent += finalizeCoarseRigidPlateCorrectionFromChunks(workspace.coarseSpace, chunkCount);
            }
            // Fused initial coarse prolongation + search initialization (p_0 = z_jacobi + Z y_0).
            detail::dispatchCellChunks(
                cellCount, workQueue, [&](std::size_t, std::uint32_t begin, std::uint32_t end) noexcept {
                    for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                        double preconditionedEast = preconditionedPointer[cellIndex].east;
                        double preconditionedNorth = preconditionedPointer[cellIndex].north;
                        if (useCoarseSpace) {
                            const std::int32_t plateIndex = platePointer[cellIndex];
                            if (plateIndex >= 0) {
                                const std::size_t offset = static_cast<std::size_t>(plateIndex) * 3U;
                                const double omegaX = coarseEulerPointer[offset + 0U];
                                const double omegaY = coarseEulerPointer[offset + 1U];
                                const double omegaZ = coarseEulerPointer[offset + 2U];
                                const auto& frame = coarseFramePointer[cellIndex];
                                preconditionedEast += omegaX * static_cast<double>(frame.northX) +
                                                      omegaY * static_cast<double>(frame.northY) +
                                                      omegaZ * static_cast<double>(frame.northZ);
                                preconditionedNorth -= omegaX * static_cast<double>(frame.eastX) +
                                                       omegaY * static_cast<double>(frame.eastY) +
                                                       omegaZ * static_cast<double>(frame.eastZ);
                            }
                        }
                        searchPointer[cellIndex] =
                            TangentVector2D{.east = preconditionedEast, .north = preconditionedNorth};
                    }
                });
        }

        // Hot PCG loop: hybrid additive (V-cycle multigrid + rigid-plate coarse deflation) on L4+, or fused 3-barrier
        // 2x2 block-Jacobi (+ rigid-plate coarse) on L1-L3.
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
                    double* localTorque =
                        useCoarseSpace ? (chunkTorqueBufferPointer + chunkIndex * coarseDimension) : nullptr;
                    if (localTorque != nullptr) {
                        std::fill(localTorque, localTorque + coarseDimension, 0.0);
                    }
                    if (hasValidMultigrid) {
                        double localMaximumAbsolute = 0.0;
                        for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                            const auto searchVector = searchPointer[cellIndex];
                            const auto actionVector = actionPointer[cellIndex];
                            solutionPointer[cellIndex].east += searchVector.east * stepAlpha;
                            solutionPointer[cellIndex].north += searchVector.north * stepAlpha;
                            const double residualEast = residualPointer[cellIndex].east - actionVector.east * stepAlpha;
                            const double residualNorth =
                                residualPointer[cellIndex].north - actionVector.north * stepAlpha;
                            residualPointer[cellIndex] = TangentVector2D{.east = residualEast, .north = residualNorth};
                            world::accumulate(localResidual,
                                              residualEast * residualEast + residualNorth * residualNorth);
                            localMaximumAbsolute = std::max(localMaximumAbsolute,
                                                            std::max(std::abs(residualEast), std::abs(residualNorth)));
                            if (localTorque != nullptr) {
                                const std::int32_t plateIndex = platePointer[cellIndex];
                                if (plateIndex >= 0) {
                                    const auto& frame = coarseFramePointer[cellIndex];
                                    const std::size_t offset = static_cast<std::size_t>(plateIndex) * 3U;
                                    localTorque[offset + 0U] += residualEast * static_cast<double>(frame.northX) -
                                                                residualNorth * static_cast<double>(frame.eastX);
                                    localTorque[offset + 1U] += residualEast * static_cast<double>(frame.northY) -
                                                                residualNorth * static_cast<double>(frame.eastY);
                                    localTorque[offset + 2U] += residualEast * static_cast<double>(frame.northZ) -
                                                                residualNorth * static_cast<double>(frame.eastZ);
                                }
                            }
                        }
                        chunkMaximumAbsoluteResidual[chunkIndex] = localMaximumAbsolute;
                    } else {
                        for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                            const auto searchVector = searchPointer[cellIndex];
                            const auto actionVector = actionPointer[cellIndex];
                            solutionPointer[cellIndex].east += searchVector.east * stepAlpha;
                            solutionPointer[cellIndex].north += searchVector.north * stepAlpha;
                            updateResidualBlockJacobiAndCoarseTorque(
                                cellIndex, residualPointer[cellIndex].east - actionVector.east * stepAlpha,
                                residualPointer[cellIndex].north - actionVector.north * stepAlpha, localResidual,
                                localRho, localTorque);
                        }
                        chunkRhoSums[chunkIndex] = world::combined(localRho);
                    }
                    chunkResidualSums[chunkIndex] = world::combined(localResidual);
                });
            completedIterations = iteration + 1U;

            residualNormSquared = detail::sumChunkReductions(chunkResidualSums);
            if (residualNormSquared <= toleranceSquared) {
                break;
            }

            double rhoNext = 0.0;
            if (hasValidMultigrid) {
                double maximumAbsoluteResidual = 0.0;
                for (const double value : chunkMaximumAbsoluteResidual) {
                    maximumAbsoluteResidual = std::max(maximumAbsoluteResidual, value);
                }
                sphericalMultigrid::applyTangentBlockMultigridPreconditioner(
                    multigridMatrixView, workspace.multigridHierarchy, residualScalars, preconditionedScalars,
                    workspace.multigridWorkspace, workQueue, maximumAbsoluteResidual, residualScalars,
                    &workspace.multigridChunkRhoSums);
                rhoNext = detail::sumChunkReductions(workspace.multigridChunkRhoSums);
                if (useCoarseSpace) {
                    rhoNext += finalizeCoarseRigidPlateCorrectionFromChunks(workspace.coarseSpace, chunkCount);
                }
            } else {
                rhoNext = detail::sumChunkReductions(chunkRhoSums);
                if (useCoarseSpace) {
                    rhoNext += finalizeCoarseRigidPlateCorrectionFromChunks(workspace.coarseSpace, chunkCount);
                }
            }
            const double beta = rhoNext / rhoCurrent;
            rhoCurrent = rhoNext;

            detail::dispatchCellChunks(
                cellCount, workQueue, [&](std::size_t, std::uint32_t begin, std::uint32_t end) noexcept {
                    for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                        double preconditionedEast = preconditionedPointer[cellIndex].east;
                        double preconditionedNorth = preconditionedPointer[cellIndex].north;
                        if (useCoarseSpace) {
                            const std::int32_t plateIndex = platePointer[cellIndex];
                            if (plateIndex >= 0) {
                                const std::size_t offset = static_cast<std::size_t>(plateIndex) * 3U;
                                const double omegaX = coarseEulerPointer[offset + 0U];
                                const double omegaY = coarseEulerPointer[offset + 1U];
                                const double omegaZ = coarseEulerPointer[offset + 2U];
                                const auto& frame = coarseFramePointer[cellIndex];
                                preconditionedEast += omegaX * static_cast<double>(frame.northX) +
                                                      omegaY * static_cast<double>(frame.northY) +
                                                      omegaZ * static_cast<double>(frame.northZ);
                                preconditionedNorth -= omegaX * static_cast<double>(frame.eastX) +
                                                       omegaY * static_cast<double>(frame.eastY) +
                                                       omegaZ * static_cast<double>(frame.eastZ);
                            }
                        }
                        searchPointer[cellIndex].east = preconditionedEast + searchPointer[cellIndex].east * beta;
                        searchPointer[cellIndex].north = preconditionedNorth + searchPointer[cellIndex].north * beta;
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
