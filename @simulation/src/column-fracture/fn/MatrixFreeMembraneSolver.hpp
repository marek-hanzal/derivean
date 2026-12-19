#pragma once

#include "matter/fn/MaterialTotals.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <mutex>
#include <span>
#include <unordered_map>
#include <vector>

namespace derivean::simulation::columnFracture {

// Compact cache-contiguous per-cell neighbor entry (eliminates random 128-byte VoronoiSphereEdge pointer chasing
// inside the PCG inner loop).
struct CompactMembraneLink {
    std::uint32_t neighborCellIndex = 0U;
    std::uint32_t edgeIndex = 0U;
    double tangentSelfX = 0.0;
    double tangentSelfY = 0.0;
    double tangentSelfZ = 0.0;
    double tangentNeighborX = 0.0;
    double tangentNeighborY = 0.0;
    double tangentNeighborZ = 0.0;
};

struct CompactMembraneGeometry {
    std::vector<CompactMembraneLink> compactLinks; // size = cellCount * 6
};

// Thread-safe cache of immutable compact unit-tangent stencils derived purely from static VoronoiSphereGrid topology.
// Keyed on (subdivisionLevel, lloydRelaxationIterations, totalCellCount) to prevent stale-tangent collisions.
[[nodiscard]] inline std::shared_ptr<const CompactMembraneGeometry> acquireCompactMembraneGeometry(
    const world::voronoiSphere::VoronoiSphereGrid& grid) {
    static std::mutex cacheMutex;
    static std::unordered_map<std::uint64_t, std::shared_ptr<const CompactMembraneGeometry>> geometryCache;
    const std::uint64_t cacheKey = (static_cast<std::uint64_t>(grid.subdivisionLevel) << 48U) ^
                                   (static_cast<std::uint64_t>(grid.lloydRelaxationIterations) << 32U) ^
                                   static_cast<std::uint64_t>(grid.totalCellCount);
    {
        std::scoped_lock lock(cacheMutex);
        if (const auto found = geometryCache.find(cacheKey); found != geometryCache.end()) {
            return found->second;
        }
    }

    auto geometry = std::make_shared<CompactMembraneGeometry>();
    const std::uint32_t cellCount = grid.totalCellCount;
    geometry->compactLinks.resize(static_cast<std::size_t>(cellCount) * 6U);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
        const std::size_t baseSlot = static_cast<std::size_t>(cellIndex) * 6U;
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
            const auto& edge = grid.edges[edgeIndex];
            const bool isFirst = (edge.firstCellIndex == cellIndex);
            const auto& tangentSelf = isFirst ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
            const auto& tangentNeighbor = isFirst ? edge.outwardTangentFromSecond : edge.outwardTangentFromFirst;
            geometry->compactLinks[baseSlot + slot] = CompactMembraneLink{
                .neighborCellIndex = isFirst ? edge.secondCellIndex : edge.firstCellIndex,
                .edgeIndex = edgeIndex,
                .tangentSelfX = tangentSelf.coordinateX,
                .tangentSelfY = tangentSelf.coordinateY,
                .tangentSelfZ = tangentSelf.coordinateZ,
                .tangentNeighborX = tangentNeighbor.coordinateX,
                .tangentNeighborY = tangentNeighbor.coordinateY,
                .tangentNeighborZ = tangentNeighbor.coordinateZ,
            };
        }
    }

    std::scoped_lock lock(cacheMutex);
    auto [iterator, inserted] = geometryCache.emplace(cacheKey, std::move(geometry));
    return iterator->second;
}

struct MembraneSolverWorkspace {
    std::shared_ptr<const CompactMembraneGeometry> geometry;
    std::vector<core::Vector3Double> displacementMeters;
    std::vector<core::Vector3Double> rightHandSideNewtons;
    std::vector<core::Vector3Double> residualNewtons;
    std::vector<core::Vector3Double> preconditionedResidual;
    std::vector<core::Vector3Double> searchDirection;
    std::vector<core::Vector3Double> operatorAction;
    std::vector<double> inverseBlockEastEast;
    std::vector<double> inverseBlockEastNorth;
    std::vector<double> inverseBlockNorthNorth;
    std::vector<double> compactLinkStiffness; // size = cellCount * 6

    void initializeGeometry(const world::voronoiSphere::VoronoiSphereGrid& grid) {
        geometry = acquireCompactMembraneGeometry(grid);
        const std::uint32_t cellCount = grid.totalCellCount;
        displacementMeters.assign(cellCount, core::Vector3Double{});
        rightHandSideNewtons.assign(cellCount, core::Vector3Double{});
        residualNewtons.assign(cellCount, core::Vector3Double{});
        preconditionedResidual.assign(cellCount, core::Vector3Double{});
        searchDirection.assign(cellCount, core::Vector3Double{});
        operatorAction.assign(cellCount, core::Vector3Double{});
        inverseBlockEastEast.assign(cellCount, 0.0);
        inverseBlockEastNorth.assign(cellCount, 0.0);
        inverseBlockNorthNorth.assign(cellCount, 0.0);
        compactLinkStiffness.assign(static_cast<std::size_t>(cellCount) * 6U, 0.0);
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

inline constexpr std::size_t membraneSolverChunkSize = 1024U;

template <typename Callback>
inline void dispatchCellChunks(std::uint32_t cellCount, core::WorkQueue* workQueue, Callback&& callback) {
    const std::size_t chunkCount =
        (static_cast<std::size_t>(cellCount) + membraneSolverChunkSize - 1U) / membraneSolverChunkSize;
    if (workQueue != nullptr && chunkCount > 1U) {
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
            const std::uint32_t begin = static_cast<std::uint32_t>(chunkIndex * membraneSolverChunkSize);
            const std::uint32_t end =
                std::min<std::uint32_t>(cellCount, begin + static_cast<std::uint32_t>(membraneSolverChunkSize));
            callback(chunkIndex, begin, end);
        });
    } else {
        // Iterate the exact same chunk boundaries on 1T as on NT so CompensatedSum reductions are bitwise identical
        // across all planetary resolutions (L1..L7).
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            const std::uint32_t begin = static_cast<std::uint32_t>(chunkIndex * membraneSolverChunkSize);
            const std::uint32_t end =
                std::min<std::uint32_t>(cellCount, begin + static_cast<std::uint32_t>(membraneSolverChunkSize));
            callback(chunkIndex, begin, end);
        }
    }
}

[[nodiscard]] inline double sumChunkReductions(std::span<const double> chunkTotals) noexcept {
    world::CompensatedSum sum{};
    for (const double value : chunkTotals) {
        world::accumulate(sum, value);
    }
    return world::combined(sum);
}

inline void refreshCompactStiffnessAndPreconditioner(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                     std::span<const double> cellBasalStiffnessNewtonsPerMeter,
                                                     std::span<const double> edgeSpringStiffnessNewtonsPerMeter,
                                                     MembraneSolverWorkspace& workspace, core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = grid.totalCellCount;
    dispatchCellChunks(cellCount, workQueue, [&](std::size_t, std::uint32_t begin, std::uint32_t end) noexcept {
        for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
            const double basalStiffness = cellBasalStiffnessNewtonsPerMeter[cellIndex];
            const auto& east = grid.cellEastTangents[cellIndex];
            const auto& north = grid.cellNorthTangents[cellIndex];
            double diagonalEastEast = basalStiffness;
            double diagonalEastNorth = 0.0;
            double diagonalNorthNorth = basalStiffness;

            const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
            const std::size_t baseSlot = static_cast<std::size_t>(cellIndex) * 6U;
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const auto& link = workspace.geometry->compactLinks[baseSlot + slot];
                const double springStiffness = edgeSpringStiffnessNewtonsPerMeter[link.edgeIndex];
                workspace.compactLinkStiffness[baseSlot + slot] = springStiffness;
                const double tangentEast = link.tangentSelfX * east.coordinateX + link.tangentSelfY * east.coordinateY +
                                           link.tangentSelfZ * east.coordinateZ;
                const double tangentNorth = link.tangentSelfX * north.coordinateX +
                                            link.tangentSelfY * north.coordinateY +
                                            link.tangentSelfZ * north.coordinateZ;
                diagonalEastEast += springStiffness * tangentEast * tangentEast;
                diagonalEastNorth += springStiffness * tangentEast * tangentNorth;
                diagonalNorthNorth += springStiffness * tangentNorth * tangentNorth;
            }

            const double determinant = diagonalEastEast * diagonalNorthNorth - diagonalEastNorth * diagonalEastNorth;
            if (determinant > 1.0e-30) {
                const double inverseDeterminant = 1.0 / determinant;
                workspace.inverseBlockEastEast[cellIndex] = diagonalNorthNorth * inverseDeterminant;
                workspace.inverseBlockEastNorth[cellIndex] = -diagonalEastNorth * inverseDeterminant;
                workspace.inverseBlockNorthNorth[cellIndex] = diagonalEastEast * inverseDeterminant;
            } else {
                const double fallback = diagonalEastEast > 1.0e-30 ? (1.0 / diagonalEastEast) : 0.0;
                workspace.inverseBlockEastEast[cellIndex] = fallback;
                workspace.inverseBlockEastNorth[cellIndex] = 0.0;
                workspace.inverseBlockNorthNorth[cellIndex] = fallback;
            }
        }
    });
}

// Fused matrix-free SPD matvec + deterministic chunked dot product (p . A p).
[[nodiscard]] inline double applyCompactOperatorAndDot(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                       std::span<const double> cellBasalStiffnessNewtonsPerMeter,
                                                       const MembraneSolverWorkspace& workspace,
                                                       std::span<const core::Vector3Double> inputVector,
                                                       std::span<core::Vector3Double> outputVector,
                                                       std::vector<double>& chunkSums, core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = grid.totalCellCount;
    const auto* links = workspace.geometry->compactLinks.data();
    const auto* stiffnesses = workspace.compactLinkStiffness.data();
    const auto* input = inputVector.data();
    auto* output = outputVector.data();

    dispatchCellChunks(
        cellCount, workQueue, [&](std::size_t chunkIndex, std::uint32_t begin, std::uint32_t end) noexcept {
            world::CompensatedSum localDot{};
            for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                const auto& self = input[cellIndex];
                const double basal = cellBasalStiffnessNewtonsPerMeter[cellIndex];
                double forceX = self.coordinateX * basal;
                double forceY = self.coordinateY * basal;
                double forceZ = self.coordinateZ * basal;

                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                const std::size_t baseSlot = static_cast<std::size_t>(cellIndex) * 6U;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const auto& link = links[baseSlot + slot];
                    const auto& neighbor = input[link.neighborCellIndex];
                    const double contraction =
                        (self.coordinateX * link.tangentSelfX + self.coordinateY * link.tangentSelfY +
                         self.coordinateZ * link.tangentSelfZ) +
                        (neighbor.coordinateX * link.tangentNeighborX + neighbor.coordinateY * link.tangentNeighborY +
                         neighbor.coordinateZ * link.tangentNeighborZ);
                    const double coefficient = stiffnesses[baseSlot + slot] * contraction;
                    forceX += link.tangentSelfX * coefficient;
                    forceY += link.tangentSelfY * coefficient;
                    forceZ += link.tangentSelfZ * coefficient;
                }

                const auto& normal = grid.cellDirections[cellIndex];
                const double normalProjection =
                    forceX * normal.coordinateX + forceY * normal.coordinateY + forceZ * normal.coordinateZ;
                const core::Vector3Double projected{
                    forceX - normal.coordinateX * normalProjection,
                    forceY - normal.coordinateY * normalProjection,
                    forceZ - normal.coordinateZ * normalProjection,
                };
                output[cellIndex] = projected;
                world::accumulate(localDot, self.coordinateX * projected.coordinateX +
                                                self.coordinateY * projected.coordinateY +
                                                self.coordinateZ * projected.coordinateZ);
            }
            chunkSums[chunkIndex] = world::combined(localDot);
        });
    return sumChunkReductions(chunkSums);
}

} // namespace detail

// Matrix-free 2x2 tangent-block Jacobi-Preconditioned Conjugate Gradient solver for spherical lithospheric elasticity.
// Uses compact contiguous stencils + fused sweeps for high cache locality and bitwise 1T == NT determinism.
[[nodiscard]] inline MembraneSolveReport solveMatrixFreeMembraneEquilibrium(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::span<const double> cellBasalStiffnessNewtonsPerMeter,
    std::span<const double> edgeSpringStiffnessNewtonsPerMeter, MembraneSolverWorkspace& workspace,
    std::uint32_t maximumIterations, double relativeTolerance, core::WorkQueue* workQueue = nullptr) {
    const std::uint32_t cellCount = grid.totalCellCount;
    if (cellCount == 0U) {
        return {};
    }
    const std::size_t chunkCount =
        (static_cast<std::size_t>(cellCount) + detail::membraneSolverChunkSize - 1U) / detail::membraneSolverChunkSize;
    std::vector<double> chunkResidualSums(chunkCount, 0.0);
    std::vector<double> chunkRhoSums(chunkCount, 0.0);

    detail::dispatchCellChunks(cellCount, workQueue,
                               [&](std::size_t chunkIndex, std::uint32_t begin, std::uint32_t end) noexcept {
                                   world::CompensatedSum localNorm{};
                                   for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                                       const auto& rhs = workspace.rightHandSideNewtons[cellIndex];
                                       world::accumulate(localNorm, core::computeDotProduct(rhs, rhs));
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
    (void)detail::applyCompactOperatorAndDot(grid, cellBasalStiffnessNewtonsPerMeter, workspace,
                                             workspace.displacementMeters, workspace.operatorAction, chunkResidualSums,
                                             workQueue);

    // Fused initial residual + preconditioner + initial search direction.
    detail::dispatchCellChunks(
        cellCount, workQueue, [&](std::size_t chunkIndex, std::uint32_t begin, std::uint32_t end) noexcept {
            world::CompensatedSum localResidual{};
            world::CompensatedSum localRho{};
            for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                const auto residual = core::subtractVectors(workspace.rightHandSideNewtons[cellIndex],
                                                            workspace.operatorAction[cellIndex]);
                workspace.residualNewtons[cellIndex] = residual;
                world::accumulate(localResidual, core::computeDotProduct(residual, residual));

                const auto& east = grid.cellEastTangents[cellIndex];
                const auto& north = grid.cellNorthTangents[cellIndex];
                const double rEast = core::computeDotProduct(residual, east);
                const double rNorth = core::computeDotProduct(residual, north);
                const double zEast = workspace.inverseBlockEastEast[cellIndex] * rEast +
                                     workspace.inverseBlockEastNorth[cellIndex] * rNorth;
                const double zNorth = workspace.inverseBlockEastNorth[cellIndex] * rEast +
                                      workspace.inverseBlockNorthNorth[cellIndex] * rNorth;
                const core::Vector3Double zVec{
                    east.coordinateX * zEast + north.coordinateX * zNorth,
                    east.coordinateY * zEast + north.coordinateY * zNorth,
                    east.coordinateZ * zEast + north.coordinateZ * zNorth,
                };
                workspace.preconditionedResidual[cellIndex] = zVec;
                workspace.searchDirection[cellIndex] = zVec;
                world::accumulate(localRho, core::computeDotProduct(residual, zVec));
            }
            chunkResidualSums[chunkIndex] = world::combined(localResidual);
            chunkRhoSums[chunkIndex] = world::combined(localRho);
        });

    double residualNormSquared = detail::sumChunkReductions(chunkResidualSums);
    const double toleranceSquared = relativeTolerance * relativeTolerance * rightHandNormSquared;
    if (residualNormSquared <= toleranceSquared) {
        return MembraneSolveReport{
            .iterations = 0U,
            .relativeResidual = std::sqrt(residualNormSquared / rightHandNormSquared),
        };
    }
    double rhoCurrent = detail::sumChunkReductions(chunkRhoSums);

    std::uint32_t completedIterations = 0U;
    for (std::uint32_t iteration = 0U; iteration < maximumIterations; ++iteration) {
        if (!(rhoCurrent > 1.0e-60)) {
            break;
        }
        const double denominator = detail::applyCompactOperatorAndDot(
            grid, cellBasalStiffnessNewtonsPerMeter, workspace, workspace.searchDirection, workspace.operatorAction,
            chunkResidualSums, workQueue);
        if (!(denominator > 1.0e-60)) {
            break;
        }
        const double stepAlpha = rhoCurrent / denominator;

        // Fused update of u, r, z = M^-1 r, ||r||^2, and rhoNext = r . z in one memory sweep.
        detail::dispatchCellChunks(
            cellCount, workQueue, [&](std::size_t chunkIndex, std::uint32_t begin, std::uint32_t end) noexcept {
                world::CompensatedSum localResidual{};
                world::CompensatedSum localRho{};
                for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                    const auto& search = workspace.searchDirection[cellIndex];
                    const auto& action = workspace.operatorAction[cellIndex];
                    auto& displacement = workspace.displacementMeters[cellIndex];
                    displacement.coordinateX += search.coordinateX * stepAlpha;
                    displacement.coordinateY += search.coordinateY * stepAlpha;
                    displacement.coordinateZ += search.coordinateZ * stepAlpha;

                    auto& residual = workspace.residualNewtons[cellIndex];
                    residual.coordinateX -= action.coordinateX * stepAlpha;
                    residual.coordinateY -= action.coordinateY * stepAlpha;
                    residual.coordinateZ -= action.coordinateZ * stepAlpha;
                    world::accumulate(localResidual, core::computeDotProduct(residual, residual));

                    const auto& east = grid.cellEastTangents[cellIndex];
                    const auto& north = grid.cellNorthTangents[cellIndex];
                    const double rEast = core::computeDotProduct(residual, east);
                    const double rNorth = core::computeDotProduct(residual, north);
                    const double zEast = workspace.inverseBlockEastEast[cellIndex] * rEast +
                                         workspace.inverseBlockEastNorth[cellIndex] * rNorth;
                    const double zNorth = workspace.inverseBlockEastNorth[cellIndex] * rEast +
                                          workspace.inverseBlockNorthNorth[cellIndex] * rNorth;
                    const core::Vector3Double zVec{
                        east.coordinateX * zEast + north.coordinateX * zNorth,
                        east.coordinateY * zEast + north.coordinateY * zNorth,
                        east.coordinateZ * zEast + north.coordinateZ * zNorth,
                    };
                    workspace.preconditionedResidual[cellIndex] = zVec;
                    world::accumulate(localRho, core::computeDotProduct(residual, zVec));
                }
                chunkResidualSums[chunkIndex] = world::combined(localResidual);
                chunkRhoSums[chunkIndex] = world::combined(localRho);
            });
        completedIterations = iteration + 1U;

        residualNormSquared = detail::sumChunkReductions(chunkResidualSums);
        if (residualNormSquared <= toleranceSquared) {
            break;
        }
        const double rhoNext = detail::sumChunkReductions(chunkRhoSums);
        const double beta = rhoNext / rhoCurrent;
        rhoCurrent = rhoNext;

        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            auto& search = workspace.searchDirection[cellIndex];
            const auto& zVec = workspace.preconditionedResidual[cellIndex];
            search.coordinateX = zVec.coordinateX + search.coordinateX * beta;
            search.coordinateY = zVec.coordinateY + search.coordinateY * beta;
            search.coordinateZ = zVec.coordinateZ + search.coordinateZ * beta;
        }
    }

    return MembraneSolveReport{
        .iterations = completedIterations,
        .relativeResidual = std::sqrt(residualNormSquared / rightHandNormSquared),
    };
}

} // namespace derivean::simulation::columnFracture
