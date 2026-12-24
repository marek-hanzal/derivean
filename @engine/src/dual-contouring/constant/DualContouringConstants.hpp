#pragma once

#include <cstdint>

namespace derivean::engine::dualContouring {

// Quadric error function minimization and Hermite dual contouring defaults following
// Ju et al. (2002), Schaefer and Warren (2002, TR02-408), Lindstrom (2000), and Golub and Van Loan (2013,
// sections 8.5.2-8.5.5).
inline constexpr double defaultQuadricRelativeSingularValueThreshold = 0.05;
inline constexpr std::uint32_t defaultQuadricJacobiMaximumSweeps = 16U;
inline constexpr double defaultQuadricJacobiOffDiagonalTolerance = 1.0e-12;
inline constexpr double defaultCreaseNormalSplitAngleDegrees = 32.0;
inline constexpr std::uint32_t defaultHermiteBisectionIterations = 8U;
inline constexpr double minimumHermiteNormalLengthSquared = 1.0e-12;
inline constexpr double minimumQuadricEigenvalueFloor = 1.0e-14;

} // namespace derivean::engine::dualContouring
