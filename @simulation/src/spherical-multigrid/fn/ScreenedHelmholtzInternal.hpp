#pragma once

#include "spherical-multigrid/schema/CompactScalarLaplacianGeometry.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::sphericalMultigrid::detail {

// Shared matrix-free parallel Jacobi-PCG solver for weighted screened Helmholtz systems:
//   (w_i + l^2 * sum_{e=(i,j)} g_e) * x_i - l^2 * sum_{e=(i,j)} g_e * x_j = w_i * rhs_i.
[[nodiscard]] std::uint32_t solveWeightedHelmholtzJacobiConjugateGradient(
    const CompactScalarLaplacianGeometry& geometry, std::span<const double> cellWeightsSquareMeters,
    double lengthSquared, double relativeTolerance, std::span<const double> rightHandSide,
    std::vector<double>& solution, bool useWarmStart, core::WorkQueue* workQueue);

[[nodiscard]] std::uint32_t solveAreaWeightedHelmholtzMultigrid(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                                const CompactScalarLaplacianGeometry& geometry,
                                                                double smoothingLengthMeters, double lengthSquared,
                                                                std::span<const double> rightHandSide,
                                                                std::vector<double>& solution, bool useWarmStart,
                                                                core::WorkQueue* workQueue);

[[nodiscard]] std::uint32_t solveMassWeightedHelmholtzMultigrid(
    const world::voronoiSphere::VoronoiSphereGrid& grid, const CompactScalarLaplacianGeometry& geometry,
    std::span<const double> cellMassWeightsSquareMeters, double smoothingLengthMeters, double lengthSquared,
    double relativeTolerance, std::span<const double> rightHandSide, std::vector<double>& solution, bool useWarmStart,
    core::WorkQueue* workQueue);

} // namespace derivean::simulation::sphericalMultigrid::detail
