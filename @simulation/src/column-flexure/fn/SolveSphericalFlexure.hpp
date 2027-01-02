#pragma once

#include "column-flexure/constant/ColumnFlexureConstants.hpp"
#include "column-flexure/schema/FlexureSolveReport.hpp"
#include "column-flexure/schema/SphericalFlexureWorkspace.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnFlexure {

// Solves the variational SPD spherical thin-shell biharmonic flexure system for downward deflection w [m]:
//   (L * diag(D_i / A_i) * L + diag(A_i * (rho_m * g + k_mem,i))) * w = rightHandSideNewtons
// where (L u)_i = sum_{e=(i,j)} (L_e / d_e) * (u_i - u_j) = -A_i * (nabla^2 u)_i satisfies 1^T L = 0 (zero net bending
// force, giving sum A_i * (rho_m * g + k_mem,i) * w_i = sum b_i), and optional k_mem,i = E_eff * T_e / R^2 is the local
// shallow-shell (l >> 1) diagonal approximation to Turcotte, Willemann, Haxby & Norberry (1981) Eq. 11 preserving
// variational SPD structure under spatially variable D(x), T_e(x) (<= 7% error for l >= 4, +33% at l = 2 for nu = 1/3,
// non-vanishing at l = 1). Bitwise 1T == NT deterministic, strictly SPD for any D_i >= 0 and k_mem,i >= 0, exact
// local-isostasy limit when max(D_i) == 0 and k_mem,i == 0.
[[nodiscard]] FlexureSolveReport solveSphericalElasticFlexure(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::span<const double> flexuralRigidityNewtonMeters,
    double foundationDensityTimesGravityNewtonsPerCubicMeter, std::span<const double> rightHandSideNewtons,
    std::vector<double>& downwardDeflectionMeters, SphericalFlexureWorkspace& workspace,
    std::uint32_t maximumIterations = maximumFlexureSolverIterations,
    double relativeTolerance = flexureSolverRelativeTolerance, core::WorkQueue* workQueue = nullptr,
    bool warmStartFromDeflection = false, std::span<const double> membraneStiffnessNewtonsPerCubicMeter = {},
    std::span<const double> perColumnFoundationStiffnessNewtonsPerCubicMeter = {});

} // namespace derivean::simulation::columnFlexure
