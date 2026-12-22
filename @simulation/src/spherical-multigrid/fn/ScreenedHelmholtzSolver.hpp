#pragma once

#include "spherical-multigrid/schema/CompactScalarLaplacianCell.hpp"
#include "spherical-multigrid/schema/CompactScalarLaplacianGeometry.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstdint>
#include <memory>
#include <span>
#include <vector>

namespace derivean::simulation::sphericalMultigrid {

// Screened Helmholtz solver parameters (well-conditioned SPD scalar solve; 200 iterations converges cleanly on L1..L7).
inline constexpr std::uint32_t maximumHelmholtzSolverIterations = 200U;
inline constexpr double helmholtzSolverRelativeTolerance = 1.0e-5;
inline constexpr double conservativeDiffusionRelativeTolerance = 1.0e-6;

// Thread-safe cache of immutable scalar Laplacian stencils keyed on grid topology and planetary radius.
[[nodiscard]] std::shared_ptr<const CompactScalarLaplacianGeometry> acquireCompactScalarLaplacianGeometry(
    const world::voronoiSphere::VoronoiSphereGrid& grid);

// Matrix-free parallel solver for area-weighted scalar screened Helmholtz equation on VoronoiSphereGrid:
//   (A_i + sum_{e=(i,j)} l_conv^2 * (L_e / d_e)) * phi_i - sum_{e=(i,j)} l_conv^2 * (L_e / d_e) * phi_j = A_i * rhs_i
// Strictly SPD, exact zero-mean preservation, optional warm-start, bitwise 1T == NT deterministic.
[[nodiscard]] std::uint32_t solveScreenedHelmholtzScalar(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                         double smoothingLengthMeters,
                                                         std::span<const double> rightHandSide,
                                                         std::vector<double>& solution,
                                                         bool warmStartFromSolution = false,
                                                         core::WorkQueue* workQueue = nullptr);

// Matrix-free parallel solver for conservative mass-weighted implicit spherical diffusion:
//   (w_i + l_diff^2 * sum_{e=(i,j)} (L_e / d_e)) * e_i - l_diff^2 * sum_{e=(i,j)} (L_e / d_e) * e_j = w_i * rhs_i,
// where w_i = M_i / meanMantleMassPerSquareMeter [m^2]. Strictly SPD M-matrix with 1^T K_diff = 0, preserving
// sum_i M_i * e_i and using a dedicated multigrid cache slot so diffusion never evicts buoyancy/flexure hierarchies.
[[nodiscard]] std::uint32_t solveMassWeightedScreenedHelmholtzScalar(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::span<const double> cellMassWeightsSquareMeters,
    double smoothingLengthMeters, std::span<const double> rightHandSide, std::vector<double>& solution,
    bool warmStartFromSolution = false, core::WorkQueue* workQueue = nullptr,
    double relativeTolerance = conservativeDiffusionRelativeTolerance);

} // namespace derivean::simulation::sphericalMultigrid
