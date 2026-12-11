#pragma once

#include "secular-thermal/schema/MantleConvectionWorkspace.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <span>

namespace derivean::simulation::secularThermal {

// Solves the SPD spherical screened-Helmholtz system:
//   (diag(A * r) - operatorLengthSquared * Laplacian_r) * x = b
// via Jacobi-preconditioned Conjugate Gradient (Hestenes & Stiefel 1952) warm-started from solutionInOut.
// When `cellMassRatios` is empty, unit mass ratio r_i = 1 is used (cached standard stencil).
// Returns true iff the workspace is prepared, inputs are valid/finite, and the residual meets tolerance.
[[nodiscard]] bool solveScreenedSphericalHelmholtz(
    const sphere::VoronoiSphereGrid& grid, MantleConvectionWorkspace& workspace,
    double operatorLengthSquaredMetersSquared, double relativeResidualTolerance, std::uint32_t maximumIterations,
    std::span<const double> rightHandSide, double rightHandSideNormSquared, std::span<double> solutionInOut,
    std::span<const double> cellMassRatios = {}, bool reuseWeightedOperator = false) noexcept;

} // namespace derivean::simulation::secularThermal
