#include "spherical-multigrid/fn/ScreenedHelmholtzSolver.hpp"

#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "spherical-multigrid/fn/DenseCholeskySolver.hpp"
#include "spherical-multigrid/fn/ScalarConjugateGradientKernelsInternal.hpp"
#include "spherical-multigrid/fn/ScreenedHelmholtzInternal.hpp"
#include "spherical-multigrid/fn/SortedCoarseScalarLaplacianTopology.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::sphericalMultigrid {
namespace detail {

void rebuildGeometricScalarHelmholtzHierarchyInto(const ScalarMatrixView& finestMatrix,
                                                  std::uint32_t finestSubdivisionLevel, double lengthSquared,
                                                  std::span<const double> finestCellMassWeights,
                                                  ScalarMultigridHierarchy& hierarchy, core::WorkQueue* workQueue) {
    const std::size_t finestCount = finestMatrix.cellCount;
    hierarchy.coarseCycleCount = 1U;
    hierarchy.finestInverseDiagonalEntries.resize(finestCount, 0.0);
    const std::size_t finestChunkSize = planetColumns::chooseDeterministicColumnChunkSize(finestCount);
    core::WorkQueue* finestQueue = (finestCount >= 4096U) ? workQueue : nullptr;
    planetColumns::dispatchDeterministicChunks(finestCount, finestChunkSize, finestQueue,
                                               [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                                                   for (std::size_t row = beginIndex; row < endIndex; ++row) {
                                                       const double diagonal = finestMatrix.diagonalEntries[row];
                                                       hierarchy.finestInverseDiagonalEntries[row] =
                                                           (diagonal > 0.0) ? (1.0 / diagonal) : 0.0;
                                                   }
                                               });
    if (finestSubdivisionLevel < 2U) {
        hierarchy.coarseLevels.clear();
        hierarchy.hasCoarsestCholesky = false;
        return;
    }
    if (!hierarchy.geometry || hierarchy.geometry->transfersToCoarser.size() + 1U != finestSubdivisionLevel) {
        hierarchy.geometry = acquireSphericalGridHierarchy(finestSubdivisionLevel);
    }
    if (!hierarchy.geometry || hierarchy.geometry->transfersToCoarser.size() + 1U != finestSubdivisionLevel) {
        hierarchy.coarseLevels.clear();
        hierarchy.hasCoarsestCholesky = false;
        return;
    }

    const std::size_t coarseCount = static_cast<std::size_t>(finestSubdivisionLevel) - 1U;
    if (hierarchy.coarseLevels.size() != coarseCount) {
        hierarchy.coarseLevels.resize(coarseCount);
    }
    scratchMemory::ScopedPooledVector<double> currentFineMassScratch(finestCellMassWeights.size());
    scratchMemory::ScopedPooledVector<double> nextCoarseMassScratch(finestCellMassWeights.size());
    auto& currentFineMass = currentFineMassScratch.get();
    auto& nextCoarseMass = nextCoarseMassScratch.get();
    currentFineMass.assign(finestCellMassWeights.begin(), finestCellMassWeights.end());

    for (std::size_t levelIndex = coarseCount; levelIndex-- > 0U;) {
        const auto& transfer = hierarchy.geometry->transfersToCoarser[levelIndex];
        const auto& coarseGrid = *hierarchy.geometry->gridsByLevel[levelIndex];
        const auto topology = acquireSortedCoarseScalarLaplacianTopology(coarseGrid);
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
        const bool topologyReady = (level.cellCount == coarseCells) &&
                                   (level.rowOffsets.size() == topology->rowOffsets.size()) &&
                                   (level.neighborCells.size() == topology->neighborCells.size()) &&
                                   (level.lowerTriangleEnds.size() == topology->lowerTriangleEnds.size());
        if (!topologyReady) {
            level.cellCount = coarseCells;
            level.columnCount = coarseCells;
            level.rowOffsets = topology->rowOffsets;
            level.lowerTriangleEnds = topology->lowerTriangleEnds;
            level.neighborCells = topology->neighborCells;
        }
        level.diagonalEntries.resize(coarseCells);
        level.inverseDiagonalEntries.resize(coarseCells);
        level.neighborConductances.resize(topology->unitConductances.size());

        const std::size_t* rowOffsets = topology->rowOffsets.data();
        const double* unitConductances = topology->unitConductances.data();
        const double* coarseMass = nextCoarseMass.data();
        double* neighborConductances = level.neighborConductances.data();
        double* diagonalEntries = level.diagonalEntries.data();
        double* inverseDiagonalEntries = level.inverseDiagonalEntries.data();
        const std::size_t coarseChunkSize = planetColumns::chooseDeterministicColumnChunkSize(coarseCells);
        core::WorkQueue* coarseQueue = (coarseCells >= 4096U) ? workQueue : nullptr;
        planetColumns::dispatchDeterministicChunks(
            coarseCells, coarseChunkSize, coarseQueue,
            [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t row = beginIndex; row < endIndex; ++row) {
                    const std::size_t slotBegin = rowOffsets[row];
                    const std::size_t slotEnd = rowOffsets[row + 1U];
                    double laplacianDiagonalSum = 0.0;
                    for (std::size_t slot = slotBegin; slot < slotEnd; ++slot) {
                        const double conductance = lengthSquared * unitConductances[slot];
                        neighborConductances[slot] = conductance;
                        laplacianDiagonalSum += conductance;
                    }
                    const double diagonal = std::max(coarseMass[row], 0.0) + laplacianDiagonalSum;
                    diagonalEntries[row] = diagonal;
                    inverseDiagonalEntries[row] = (diagonal > 0.0) ? (1.0 / diagonal) : 0.0;
                }
            });
        currentFineMass.swap(nextCoarseMass);
    }

    factorCoarsestScalarHierarchyCholesky(hierarchy);
}

ScalarMultigridHierarchy buildGeometricScalarHelmholtzHierarchy(const ScalarMatrixView& finestMatrix,
                                                                std::uint32_t finestSubdivisionLevel,
                                                                double lengthSquared,
                                                                std::span<const double> finestCellMassWeights,
                                                                core::WorkQueue* workQueue) {
    ScalarMultigridHierarchy hierarchy{};
    rebuildGeometricScalarHelmholtzHierarchyInto(finestMatrix, finestSubdivisionLevel, lengthSquared,
                                                 finestCellMassWeights, hierarchy, workQueue);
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
