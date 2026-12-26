#include "spherical-multigrid/fn/ScreenedHelmholtzSolver.hpp"

#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "spherical-multigrid/fn/DenseCholeskySolver.hpp"
#include "spherical-multigrid/fn/ScalarConjugateGradientKernelsInternal.hpp"
#include "spherical-multigrid/fn/ScreenedHelmholtzInternal.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace derivean::simulation::sphericalMultigrid {
namespace {

struct CoarseNeighborConductance {
    std::uint32_t neighborCell = 0U;
    double conductance = 0.0;
};

} // namespace

namespace detail {

ScalarMultigridHierarchy buildGeometricScalarHelmholtzHierarchy(const ScalarMatrixView& finestMatrix,
                                                                std::uint32_t finestSubdivisionLevel,
                                                                double lengthSquared,
                                                                std::span<const double> finestCellMassWeights) {
    ScalarMultigridHierarchy hierarchy{};
    const std::size_t finestCount = finestMatrix.cellCount;
    hierarchy.radialLayerCount = 1U;
    hierarchy.hasCentralCore = false;
    hierarchy.coarseCycleCount = 1U;
    hierarchy.finestInverseDiagonalEntries.resize(finestCount, 0.0);
    for (std::size_t row = 0U; row < finestCount; ++row) {
        const double diagonal = finestMatrix.diagonalEntries[row];
        hierarchy.finestInverseDiagonalEntries[row] = (diagonal > 0.0) ? (1.0 / diagonal) : 0.0;
    }
    if (finestSubdivisionLevel < 2U) {
        return hierarchy;
    }
    hierarchy.geometry = acquireSphericalGridHierarchy(finestSubdivisionLevel);
    if (!hierarchy.geometry || hierarchy.geometry->transfersToCoarser.size() + 1U != finestSubdivisionLevel) {
        return hierarchy;
    }

    const std::size_t coarseCount = static_cast<std::size_t>(finestSubdivisionLevel) - 1U;
    hierarchy.coarseLevels.resize(coarseCount);
    std::vector<double> currentFineMass(finestCellMassWeights.begin(), finestCellMassWeights.end());
    std::vector<double> nextCoarseMass;
    std::vector<CoarseNeighborConductance> rowBuffer;
    rowBuffer.reserve(8U);

    for (std::size_t levelIndex = coarseCount; levelIndex-- > 0U;) {
        const auto& transfer = hierarchy.geometry->transfersToCoarser[levelIndex];
        const auto& coarseGrid = *hierarchy.geometry->gridsByLevel[levelIndex];
        const std::uint32_t coarseCells = coarseGrid.totalCellCount;
        nextCoarseMass.assign(coarseCells, 0.0);
        for (std::uint32_t fineCell = 0U; fineCell < transfer.fineCellCount; ++fineCell) {
            const double mass = currentFineMass[fineCell];
            const auto& vertices = transfer.barycentricCoarseCells[fineCell];
            const auto& weights = transfer.barycentricWeights[fineCell];
            nextCoarseMass[vertices[0]] += weights[0] * mass;
            nextCoarseMass[vertices[1]] += weights[1] * mass;
            nextCoarseMass[vertices[2]] += weights[2] * mass;
        }

        auto& level = hierarchy.coarseLevels[levelIndex];
        level.cellCount = coarseCells;
        level.columnCount = coarseCells;
        level.rowOffsets.resize(static_cast<std::size_t>(coarseCells) + 1U, 0U);
        level.diagonalEntries.resize(coarseCells, 0.0);
        level.inverseDiagonalEntries.resize(coarseCells, 0.0);
        level.lowerTriangleEnds.resize(coarseCells, 0U);
        level.neighborCells.reserve(static_cast<std::size_t>(coarseCells) * 6U);
        level.neighborConductances.reserve(static_cast<std::size_t>(coarseCells) * 6U);

        for (std::uint32_t row = 0U; row < coarseCells; ++row) {
            rowBuffer.clear();
            double laplacianDiagonalSum = 0.0;
            const std::uint8_t neighborCount = coarseGrid.cellPolygonVertexCounts[row];
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const auto& edge = coarseGrid.edges[coarseGrid.cellIncidentEdgeIndices[row][slot]];
                const std::uint32_t neighborIndex =
                    (edge.firstCellIndex == row) ? edge.secondCellIndex : edge.firstCellIndex;
                const double conductance =
                    lengthSquared * (edge.edgeLengthMeters / std::max(edge.centerDistanceMeters, 1.0e-12));
                rowBuffer.push_back(
                    CoarseNeighborConductance{.neighborCell = neighborIndex, .conductance = conductance});
                laplacianDiagonalSum += conductance;
            }
            std::ranges::sort(rowBuffer, {}, &CoarseNeighborConductance::neighborCell);
            level.rowOffsets[row] = level.neighborCells.size();
            std::size_t lowerEnd = level.rowOffsets[row];
            for (const auto& entry : rowBuffer) {
                level.neighborCells.push_back(entry.neighborCell);
                level.neighborConductances.push_back(entry.conductance);
                if (entry.neighborCell < row) {
                    ++lowerEnd;
                }
            }
            level.lowerTriangleEnds[row] = lowerEnd;
            const double diagonal = std::max(nextCoarseMass[row], 0.0) + laplacianDiagonalSum;
            level.diagonalEntries[row] = diagonal;
            level.inverseDiagonalEntries[row] = (diagonal > 0.0) ? (1.0 / diagonal) : 0.0;
        }
        level.rowOffsets[coarseCells] = level.neighborCells.size();
        currentFineMass.swap(nextCoarseMass);
    }

    factorCoarsestScalarHierarchyCholesky(hierarchy);
    return hierarchy;
}

void factorCoarsestScalarHierarchyCholesky(ScalarMultigridHierarchy& hierarchy) {
    if (hierarchy.coarseLevels.empty()) {
        hierarchy.hasCoarsestCholesky = false;
        return;
    }
    const auto& coarsest = hierarchy.coarseLevels.front();
    const std::size_t dimension = coarsest.cellCount;
    if (dimension == 0U || dimension > 1024U) {
        hierarchy.hasCoarsestCholesky = false;
        return;
    }
    std::vector<double> packedLowerTriangle((dimension * (dimension + 1U)) / 2U, 0.0);
    for (std::size_t row = 0U; row < dimension; ++row) {
        const std::size_t rowBase = (row * (row + 1U)) / 2U;
        packedLowerTriangle[rowBase + row] = coarsest.diagonalEntries[row];
        for (std::size_t slot = coarsest.rowOffsets[row]; slot < coarsest.lowerTriangleEnds[row]; ++slot) {
            packedLowerTriangle[rowBase + coarsest.neighborCells[slot]] = -coarsest.neighborConductances[slot];
        }
    }
    hierarchy.hasCoarsestCholesky =
        factorDenseSymmetricPositiveDefinite(dimension, packedLowerTriangle, hierarchy.coarsestCholesky);
}

} // namespace detail

namespace {

[[nodiscard]] bool prepareSolutionAndSelectMultigrid(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                     double smoothingLengthMeters, std::vector<double>& solution,
                                                     bool warmStartFromSolution, bool& useWarmStartOutput) {
    useWarmStartOutput = warmStartFromSolution && solution.size() == grid.totalCellCount;
    if (!useWarmStartOutput) {
        solution.assign(grid.totalCellCount, 0.0);
    }
    const double cellSpacingMeters = grid.meanCellSpacingKilometers * 1000.0;
    return grid.subdivisionLevel >= 3U && smoothingLengthMeters > 3.5 * cellSpacingMeters;
}

} // namespace

std::uint32_t solveScreenedHelmholtzScalar(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                           double smoothingLengthMeters, std::span<const double> rightHandSide,
                                           std::vector<double>& solution, bool warmStartFromSolution,
                                           core::WorkQueue* workQueue, double relativeTolerance) {
    const std::uint32_t cellCount = grid.totalCellCount;
    if (cellCount == 0U || rightHandSide.size() != cellCount) {
        solution.clear();
        return 0U;
    }

    bool useWarmStart = false;
    const bool useMultigrid =
        prepareSolutionAndSelectMultigrid(grid, smoothingLengthMeters, solution, warmStartFromSolution, useWarmStart);
    const auto geometry = acquireCompactScalarLaplacianGeometry(grid);
    const double lengthSquared = smoothingLengthMeters * smoothingLengthMeters;

    // Long-wavelength whole-mantle screened Helmholtz solves (l_conv > 3.5*dx) use spherical geometric multigrid
    // V-cycle PCG. Short-wavelength solves (l <= 3.5*dx) converge in a few warm-started Jacobi-PCG sweeps.
    if (useMultigrid) {
        return detail::solveAreaWeightedHelmholtzMultigrid(grid, *geometry, smoothingLengthMeters, lengthSquared,
                                                           relativeTolerance, rightHandSide, solution, useWarmStart,
                                                           workQueue);
    }

    return detail::solveWeightedHelmholtzJacobiConjugateGradient(*geometry, grid.cellAreasSquareMeters, lengthSquared,
                                                                 relativeTolerance, rightHandSide, solution,
                                                                 useWarmStart, workQueue);
}

std::uint32_t solveMassWeightedScreenedHelmholtzScalar(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                       std::span<const double> cellMassWeightsSquareMeters,
                                                       double smoothingLengthMeters,
                                                       std::span<const double> rightHandSide,
                                                       std::vector<double>& solution, bool warmStartFromSolution,
                                                       core::WorkQueue* workQueue, double relativeTolerance) {
    const std::uint32_t cellCount = grid.totalCellCount;
    if (cellCount == 0U || cellMassWeightsSquareMeters.size() != cellCount || rightHandSide.size() != cellCount) {
        solution.clear();
        return 0U;
    }
    bool hasPositiveWeight = false;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double cellWeight = cellMassWeightsSquareMeters[cellIndex];
        if (!std::isfinite(cellWeight) || cellWeight < 0.0) {
            return 0U;
        }
        if (cellWeight > 0.0) {
            hasPositiveWeight = true;
        }
    }
    if (!hasPositiveWeight) {
        return 0U;
    }

    bool useWarmStart = false;
    const bool useMultigrid =
        prepareSolutionAndSelectMultigrid(grid, smoothingLengthMeters, solution, warmStartFromSolution, useWarmStart);
    const auto geometry = acquireCompactScalarLaplacianGeometry(grid);
    const double lengthSquared = smoothingLengthMeters * smoothingLengthMeters;

    if (useMultigrid) {
        return detail::solveMassWeightedHelmholtzMultigrid(grid, *geometry, cellMassWeightsSquareMeters,
                                                           smoothingLengthMeters, lengthSquared, relativeTolerance,
                                                           rightHandSide, solution, useWarmStart, workQueue);
    }

    return detail::solveWeightedHelmholtzJacobiConjugateGradient(*geometry, cellMassWeightsSquareMeters, lengthSquared,
                                                                 relativeTolerance, rightHandSide, solution,
                                                                 useWarmStart, workQueue);
}

} // namespace derivean::simulation::sphericalMultigrid
