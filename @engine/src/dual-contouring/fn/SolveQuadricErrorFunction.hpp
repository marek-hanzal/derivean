#pragma once

#include "dual-contouring/constant/DualContouringConstants.hpp"
#include "dual-contouring/schema/QuadricErrorFunction.hpp"
#include "dual-contouring/schema/QuadricSolution.hpp"

#include <glm/vec3.hpp>

namespace derivean::engine::dualContouring {

// Initialize an empty quadric error function accumulator anchored at referenceOriginMeters (Lindstrom 2000; Ju et al.
// 2002).
[[nodiscard]] QuadricErrorFunction initializeQuadricErrorFunction(glm::dvec3 referenceOriginMeters) noexcept;

// Accumulate one oriented Hermite plane constraint relative to quadricErrorFunction.referenceOriginMeters.
void accumulateQuadricPlane(QuadricErrorFunction& quadricErrorFunction, glm::dvec3 planePointMeters,
                            glm::dvec3 unitPlaneNormal) noexcept;

// Evaluate the non-negative sum of squared point-to-plane distances at queryPointMeters.
[[nodiscard]] double evaluateQuadricResidualSquareMeters(const QuadricErrorFunction& quadricErrorFunction,
                                                         glm::dvec3 queryPointMeters) noexcept;

// Solve the mass-point-centered quadric error function using cyclic Jacobi symmetric eigendecomposition
// (Golub and Van Loan 2013, sections 8.5.2-8.5.5) and truncated Moore-Penrose pseudoinverse with optional cell-bounds
// ray clamping (Ju et al. 2002; Schaefer and Warren 2002, TR02-408).
[[nodiscard]] QuadricSolution solveQuadricErrorFunction(
    const QuadricErrorFunction& quadricErrorFunction, glm::dvec3 cellMinimumMeters, glm::dvec3 cellMaximumMeters,
    double relativeSingularValueThreshold = defaultQuadricRelativeSingularValueThreshold,
    bool clampToCellBounds = true) noexcept;

} // namespace derivean::engine::dualContouring
