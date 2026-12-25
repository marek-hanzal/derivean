#include "spherical-multigrid/fn/ScreenedHelmholtzSolver.hpp"

#include "spherical-multigrid/fn/ScreenedHelmholtzInternal.hpp"

#include <cmath>
#include <cstdint>

namespace derivean::simulation::sphericalMultigrid {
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
