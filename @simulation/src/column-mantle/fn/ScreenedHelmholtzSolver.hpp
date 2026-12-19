#pragma once

#include "column-mantle/constant/ColumnMantleConstants.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <mutex>
#include <span>
#include <unordered_map>
#include <vector>

namespace derivean::simulation::columnMantle {

// Cached static scalar Laplacian stencil cell derived purely from immutable VoronoiSphereGrid geometry.
struct CompactScalarLaplacianCell {
    std::array<std::uint32_t, 6U> neighborCellIndices{};
    std::array<double, 6U> geometricEdgeFactors{}; // L_e / d_e [dimensionless]
    double cellAreaSquareMeters = 0.0;
    double geometricDiagonalSum = 0.0;
    std::uint8_t neighborCount = 0U;
};

struct CompactScalarLaplacianGeometry {
    std::vector<CompactScalarLaplacianCell> cells;
};

// Thread-safe cache of immutable scalar Laplacian stencils keyed on grid topology and planetary radius.
[[nodiscard]] inline std::shared_ptr<const CompactScalarLaplacianGeometry> acquireCompactScalarLaplacianGeometry(
    const world::voronoiSphere::VoronoiSphereGrid& grid) {
    static std::mutex cacheMutex;
    static std::unordered_map<std::uint64_t, std::shared_ptr<const CompactScalarLaplacianGeometry>> geometryCache;
    const std::uint64_t radiusBits = std::bit_cast<std::uint64_t>(grid.planetRadiusMeters);
    const std::uint64_t cacheKey = (static_cast<std::uint64_t>(grid.subdivisionLevel) << 48U) ^
                                   (static_cast<std::uint64_t>(grid.lloydRelaxationIterations) << 32U) ^
                                   static_cast<std::uint64_t>(grid.totalCellCount) ^
                                   (radiusBits * 0x9E3779B97F4A7C15ULL);
    {
        std::scoped_lock lock(cacheMutex);
        if (const auto found = geometryCache.find(cacheKey); found != geometryCache.end()) {
            return found->second;
        }
    }

    auto geometry = std::make_shared<CompactScalarLaplacianGeometry>();
    const std::uint32_t cellCount = grid.totalCellCount;
    geometry->cells.resize(cellCount);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        auto& cell = geometry->cells[cellIndex];
        cell.cellAreaSquareMeters = grid.cellAreasSquareMeters[cellIndex];
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
        cell.neighborCount = neighborCount;
        double diagonalSum = 0.0;
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
            const auto& edge = grid.edges[edgeIndex];
            const std::uint32_t neighborIndex =
                (edge.firstCellIndex == cellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
            const double geometricFactor = edge.edgeLengthMeters / std::max(edge.centerDistanceMeters, 1.0);
            cell.neighborCellIndices[slot] = neighborIndex;
            cell.geometricEdgeFactors[slot] = geometricFactor;
            diagonalSum += geometricFactor;
        }
        cell.geometricDiagonalSum = diagonalSum;
    }

    std::scoped_lock lock(cacheMutex);
    if (geometryCache.size() >= 16U) {
        geometryCache.clear();
    }
    auto [iterator, inserted] = geometryCache.emplace(cacheKey, std::move(geometry));
    return iterator->second;
}

// Matrix-free parallel Jacobi-PCG solver for scalar screened Helmholtz equation on VoronoiSphereGrid:
//   (A_i + sum_{e=(i,j)} l_conv^2 * (L_e / d_e)) * phi_i - sum_{e=(i,j)} l_conv^2 * (L_e / d_e) * phi_j = A_i * rhs_i
// Strictly SPD, exact zero-mean preservation, optional warm-start, bitwise 1T == NT deterministic.
[[nodiscard]] inline std::uint32_t solveScreenedHelmholtzScalar(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                                double smoothingLengthMeters,
                                                                std::span<const double> rightHandSide,
                                                                std::vector<double>& solution,
                                                                bool warmStartFromSolution = false,
                                                                core::WorkQueue* workQueue = nullptr) {
    const std::uint32_t cellCount = grid.totalCellCount;
    if (cellCount == 0U) {
        solution.clear();
        return 0U;
    }
    const bool useWarmStart = warmStartFromSolution && solution.size() == cellCount;
    if (!useWarmStart) {
        solution.assign(cellCount, 0.0);
    }

    const auto geometry = acquireCompactScalarLaplacianGeometry(grid);
    const auto* cells = geometry->cells.data();
    const double lengthSquared = smoothingLengthMeters * smoothingLengthMeters;
    const std::size_t chunkCount =
        planetColumns::computeDeterministicChunkCount(cellCount, planetColumns::deterministicColumnChunkSize);

    std::vector<double> inverseDiagonal(cellCount, 0.0);
    std::vector<double> residual(cellCount, 0.0);
    std::vector<double> preconditioned(cellCount, 0.0);
    std::vector<double> search(cellCount, 0.0);
    std::vector<double> action(cellCount, 0.0);
    std::vector<double> chunkPrimarySums(chunkCount, 0.0);
    std::vector<double> chunkSecondarySums(chunkCount, 0.0);

    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localRightHandSideNorm{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const auto& cell = cells[cellIndex];
                const double weighted = cell.cellAreaSquareMeters * rightHandSide[cellIndex];
                world::accumulate(localRightHandSideNorm, weighted * weighted);
                const double diagonal = cell.cellAreaSquareMeters + lengthSquared * cell.geometricDiagonalSum;
                inverseDiagonal[cellIndex] = diagonal > 1.0e-30 ? (1.0 / diagonal) : 0.0;
                residual[cellIndex] = weighted;
            }
            chunkPrimarySums[chunkIndex] = world::combined(localRightHandSideNorm);
        });

    const double rightHandSideNormSquared = planetColumns::sumDeterministicChunkTotals(chunkPrimarySums);
    if (!(rightHandSideNormSquared > 1.0e-30)) {
        std::fill(solution.begin(), solution.end(), 0.0);
        return 0U;
    }
    const double toleranceSquared =
        helmholtzSolverRelativeTolerance * helmholtzSolverRelativeTolerance * rightHandSideNormSquared;

    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localResidualNorm{};
            world::CompensatedSum localRho{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                double residualValue = residual[cellIndex];
                if (useWarmStart) {
                    const auto& cell = cells[cellIndex];
                    const double selfValue = solution[cellIndex];
                    double laplacianTerm = 0.0;
                    for (std::uint8_t slot = 0U; slot < cell.neighborCount; ++slot) {
                        laplacianTerm +=
                            cell.geometricEdgeFactors[slot] * (selfValue - solution[cell.neighborCellIndices[slot]]);
                    }
                    residualValue -= cell.cellAreaSquareMeters * selfValue + lengthSquared * laplacianTerm;
                    residual[cellIndex] = residualValue;
                }
                world::accumulate(localResidualNorm, residualValue * residualValue);
                const double preconditionedValue = inverseDiagonal[cellIndex] * residualValue;
                preconditioned[cellIndex] = preconditionedValue;
                search[cellIndex] = preconditionedValue;
                world::accumulate(localRho, residualValue * preconditionedValue);
            }
            chunkPrimarySums[chunkIndex] = world::combined(localResidualNorm);
            chunkSecondarySums[chunkIndex] = world::combined(localRho);
        });

    if (planetColumns::sumDeterministicChunkTotals(chunkPrimarySums) <= toleranceSquared) {
        return 0U;
    }
    double rhoCurrent = planetColumns::sumDeterministicChunkTotals(chunkSecondarySums);

    std::uint32_t completedIterations = 0U;
    for (std::uint32_t iteration = 0U; iteration < maximumHelmholtzSolverIterations; ++iteration) {
        if (!(rhoCurrent > 1.0e-60)) {
            break;
        }
        planetColumns::dispatchDeterministicChunks(
            cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum localDenominator{};
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    const auto& cell = cells[cellIndex];
                    const double selfValue = search[cellIndex];
                    double laplacianTerm = 0.0;
                    for (std::uint8_t slot = 0U; slot < cell.neighborCount; ++slot) {
                        laplacianTerm +=
                            cell.geometricEdgeFactors[slot] * (selfValue - search[cell.neighborCellIndices[slot]]);
                    }
                    const double result = cell.cellAreaSquareMeters * selfValue + lengthSquared * laplacianTerm;
                    action[cellIndex] = result;
                    world::accumulate(localDenominator, selfValue * result);
                }
                chunkPrimarySums[chunkIndex] = world::combined(localDenominator);
            });

        const double denominator = planetColumns::sumDeterministicChunkTotals(chunkPrimarySums);
        if (!(denominator > 1.0e-60)) {
            break;
        }
        const double stepAlpha = rhoCurrent / denominator;

        planetColumns::dispatchDeterministicChunks(
            cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum localResidualNorm{};
                world::CompensatedSum localNextRho{};
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    solution[cellIndex] += stepAlpha * search[cellIndex];
                    const double updatedResidual = residual[cellIndex] - stepAlpha * action[cellIndex];
                    residual[cellIndex] = updatedResidual;
                    world::accumulate(localResidualNorm, updatedResidual * updatedResidual);
                    const double preconditionedValue = inverseDiagonal[cellIndex] * updatedResidual;
                    preconditioned[cellIndex] = preconditionedValue;
                    world::accumulate(localNextRho, updatedResidual * preconditionedValue);
                }
                chunkPrimarySums[chunkIndex] = world::combined(localResidualNorm);
                chunkSecondarySums[chunkIndex] = world::combined(localNextRho);
            });

        completedIterations = iteration + 1U;
        if (planetColumns::sumDeterministicChunkTotals(chunkPrimarySums) <= toleranceSquared) {
            break;
        }
        const double rhoNext = planetColumns::sumDeterministicChunkTotals(chunkSecondarySums);
        const double beta = rhoNext / rhoCurrent;
        rhoCurrent = rhoNext;

        planetColumns::dispatchDeterministicChunks(
            cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
            [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    search[cellIndex] = preconditioned[cellIndex] + beta * search[cellIndex];
                }
            });
    }
    return completedIterations;
}

} // namespace derivean::simulation::columnMantle
