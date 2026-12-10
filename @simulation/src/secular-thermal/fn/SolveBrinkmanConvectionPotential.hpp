#pragma once

#include "secular-thermal/schema/MantleConvectionWorkspace.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <span>

namespace derivean::simulation::secularThermal {

// Solves the SPD spherical screened-Helmholtz system (A - operatorLengthSquared * Laplacian) * x = b
// via Jacobi-preconditioned Conjugate Gradient (Hestenes & Stiefel 1952) warm-started from solutionInOut.
// Returns true iff the workspace is prepared, inputs are valid/finite, and the residual meets tolerance.
[[nodiscard]] bool solveScreenedSphericalHelmholtz(
    const sphere::VoronoiSphereGrid& grid,
    MantleConvectionWorkspace& workspace,
    double operatorLengthSquaredMetersSquared,
    double relativeResidualTolerance,
    std::uint32_t maximumIterations,
    std::span<const double> rightHandSide,
    double rightHandSideNormSquared,
    std::span<double> solutionInOut
) noexcept;

} // namespace derivean::simulation::secularThermal
