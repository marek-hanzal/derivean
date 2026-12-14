#pragma once
#include <cstddef>

namespace derivean::simulation::hydrostatic {
struct BalanceDiagnostics {
    std::size_t worstPoint{};
    // Euclidean residual divided by the gravitational load of that same volume.
    double maximumRelativeForceResidual{};
    double maximumRelativeForceMagnitudeError{};
    double maximumDirectionErrorRadians{};
    double maximumResidualMetersPerSecondSquared{};
    // Mass-weighted root mean square of the residual acceleration, divided by GM/R².
    double relativeRootMeanSquareResidual{};
    double equivalentRadiusMeters{};
    double maximumRelativeRadiusError{};
    // S05 point field versus the equal-volume sphere on the two extreme rays of each shell.
    double maximumFieldDifferenceMetersPerSecondSquared{};
};
} // namespace derivean::simulation::hydrostatic
