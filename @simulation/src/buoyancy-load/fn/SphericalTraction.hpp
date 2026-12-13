#pragma once

#include <optional>

namespace derivean::simulation::planet {

// Unit radial virtual speed at the plate base, zero at the core, zero shear at both.
// Integrates speed times (radius / basalRadiusMeters)^2 over the ordered interval
// inside the shell. Multiply by outward force per volume to get support in pascals.
// angularWaveNumber = sqrt(degree * (degree + 1)) in [0, 110]. Zero gives the
// long-wave limit. A uniform expansion would violate incompressibility.
// Invalid geometry, unsupported wave numbers and arithmetic failure return nullopt.
[[nodiscard]] std::optional<double> sphericalTractionDepthMeters(double innerRadiusMeters, double outerRadiusMeters,
                                                                 double coreRadiusMeters, double basalRadiusMeters,
                                                                 double angularWaveNumber);

} // namespace derivean::simulation::planet
