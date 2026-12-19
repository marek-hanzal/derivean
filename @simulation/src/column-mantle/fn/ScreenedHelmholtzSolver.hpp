#pragma once

#include "column-mantle/constant/ColumnMantleConstants.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnMantle {

// Compact cache-friendly scalar neighbor stencil for fast matrix-free screened Helmholtz solves on VoronoiSphereGrid.
struct CompactScalarStencilCell {
    std::array<std::uint32_t, 6U> neighborCellIndices{};
    std::array<double, 6U> edgeWeights{};
    double cellAreaSquareMeters = 0.0;
    double inverseDiagonal = 0.0;
    std::uint8_t neighborCount = 0U;
};

// Matrix-free Jacobi-PCG solver for scalar screened Helmholtz equation on VoronoiSphereGrid:
//   (A_i + sum_{e=(i,j)} l_conv^2 * (L_e / d_e)) * phi_i - sum_{e=(i,j)} l_conv^2 * (L_e / d_e) * phi_j = A_i * rhs_i
// Strictly SPD, exact zero-mean preservation, bitwise deterministic.
[[nodiscard]] inline std::uint32_t solveScreenedHelmholtzScalar(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                                double smoothingLengthMeters,
                                                                std::span<const double> rightHandSide,
                                                                std::vector<double>& solution) {
    const std::uint32_t cellCount = grid.totalCellCount;
    solution.assign(cellCount, 0.0);
    if (cellCount == 0U) {
        return 0U;
    }

    const double lengthSquared = smoothingLengthMeters * smoothingLengthMeters;
    std::vector<CompactScalarStencilCell> stencil(cellCount);
    std::vector<double> rhsWeighted(cellCount, 0.0);
    world::CompensatedSum rhsNormSum{};

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        auto& cell = stencil[cellIndex];
        const double area = grid.cellAreasSquareMeters[cellIndex];
        cell.cellAreaSquareMeters = area;
        const double weighted = area * rightHandSide[cellIndex];
        rhsWeighted[cellIndex] = weighted;
        world::accumulate(rhsNormSum, weighted * weighted);

        double diagonal = area;
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
        cell.neighborCount = neighborCount;
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
            const auto& edge = grid.edges[edgeIndex];
            const std::uint32_t neighborIndex =
                (edge.firstCellIndex == cellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
            const double weight = lengthSquared * (edge.edgeLengthMeters / std::max(edge.centerDistanceMeters, 1.0));
            cell.neighborCellIndices[slot] = neighborIndex;
            cell.edgeWeights[slot] = weight;
            diagonal += weight;
        }
        cell.inverseDiagonal = diagonal > 1.0e-30 ? (1.0 / diagonal) : 0.0;
    }

    const double rhsNormSquared = world::combined(rhsNormSum);
    if (!(rhsNormSquared > 1.0e-30)) {
        return 0U;
    }

    std::vector<double> residual = rhsWeighted;
    std::vector<double> preconditioned(cellCount, 0.0);
    std::vector<double> search(cellCount, 0.0);
    std::vector<double> action(cellCount, 0.0);

    world::CompensatedSum rhoSum{};
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double zValue = stencil[cellIndex].inverseDiagonal * residual[cellIndex];
        preconditioned[cellIndex] = zValue;
        search[cellIndex] = zValue;
        world::accumulate(rhoSum, residual[cellIndex] * zValue);
    }
    double rhoCurrent = world::combined(rhoSum);
    const double toleranceSquared =
        helmholtzSolverRelativeTolerance * helmholtzSolverRelativeTolerance * rhsNormSquared;

    std::uint32_t completedIterations = 0U;
    for (std::uint32_t iteration = 0U; iteration < maximumHelmholtzSolverIterations; ++iteration) {
        if (!(rhoCurrent > 1.0e-60)) {
            break;
        }
        world::CompensatedSum denominatorSum{};
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const auto& cell = stencil[cellIndex];
            const double selfValue = search[cellIndex];
            double result = cell.cellAreaSquareMeters * selfValue;
            for (std::uint8_t slot = 0U; slot < cell.neighborCount; ++slot) {
                result += cell.edgeWeights[slot] * (selfValue - search[cell.neighborCellIndices[slot]]);
            }
            action[cellIndex] = result;
            world::accumulate(denominatorSum, selfValue * result);
        }

        const double denominator = world::combined(denominatorSum);
        if (!(denominator > 1.0e-60)) {
            break;
        }
        const double stepAlpha = rhoCurrent / denominator;

        world::CompensatedSum residualNormSum{};
        world::CompensatedSum nextRhoSum{};
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            solution[cellIndex] += stepAlpha * search[cellIndex];
            residual[cellIndex] -= stepAlpha * action[cellIndex];
            world::accumulate(residualNormSum, residual[cellIndex] * residual[cellIndex]);
            const double zValue = stencil[cellIndex].inverseDiagonal * residual[cellIndex];
            preconditioned[cellIndex] = zValue;
            world::accumulate(nextRhoSum, residual[cellIndex] * zValue);
        }
        completedIterations = iteration + 1U;
        if (world::combined(residualNormSum) <= toleranceSquared) {
            break;
        }
        const double rhoNext = world::combined(nextRhoSum);
        const double beta = rhoNext / rhoCurrent;
        rhoCurrent = rhoNext;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            search[cellIndex] = preconditioned[cellIndex] + beta * search[cellIndex];
        }
    }
    return completedIterations;
}

} // namespace derivean::simulation::columnMantle
