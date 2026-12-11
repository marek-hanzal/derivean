#pragma once

#include "secular-thermal/schema/MantleConvectionWorkspace.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <span>

namespace derivean::simulation::secularThermal {

// Validates mass-ratio and per-edge length inputs, performs exact element-by-element cache comparison, and builds (or
// safely reuses when inputs, mode flags, and scalar length all match bit-identically) the symmetric weighted 6-tap
// gather Helmholtz stencil `(diag(A * r) + L_{r, l^2})` inside `workspace`. Returns false on any non-finite or
// out-of-domain input without marking the cache valid.
[[nodiscard]] bool prepareWeightedSphericalHelmholtzOperator(
    const sphere::VoronoiSphereGrid& grid, MantleConvectionWorkspace& workspace,
    double operatorLengthSquaredMetersSquared, std::span<const double> cellMassRatios,
    std::span<const double> edgeOperatorLengthSquaredMetersSquared, bool reuseWeightedOperator) noexcept;

// Solves the SPD spherical screened-Helmholtz system:
//   (diag(A * r) - Laplacian_{r, l^2}) * x = b
// via Jacobi-preconditioned Conjugate Gradient (Hestenes & Stiefel 1952) warm-started from solutionInOut.
// When `cellMassRatios` is empty, unit mass ratio r_i = 1 is used; when `edgeOperatorLengthSquaredMetersSquared` is
// empty, uniform `operatorLengthSquaredMetersSquared` is used on every edge (cached standard stencil when both are
// empty). Setting `reuseWeightedOperator = true` permits skipping stencil assembly only when all inputs pass
// validation and match the cached weighted operator's mode, scalar length, and exact input arrays element-by-element.
// Returns true iff the workspace is prepared, inputs are valid/finite, and the true residual meets tolerance.
[[nodiscard]] bool solveScreenedSphericalHelmholtz(
    const sphere::VoronoiSphereGrid& grid, MantleConvectionWorkspace& workspace,
    double operatorLengthSquaredMetersSquared, double relativeResidualTolerance, std::uint32_t maximumIterations,
    std::span<const double> rightHandSide, double rightHandSideNormSquared, std::span<double> solutionInOut,
    std::span<const double> cellMassRatios = {}, bool reuseWeightedOperator = false,
    std::span<const double> edgeOperatorLengthSquaredMetersSquared = {}) noexcept;

} // namespace derivean::simulation::secularThermal
