#pragma once

#include "interior/schema/HydrostaticState.hpp"

namespace derivean::simulation::interior {

// Pressurize an initially liquid column along its isentrope.
[[nodiscard]] HydrostaticState surfaceState(double enclosedMassKilograms, double pressurePascals,
                                            double potentialTemperatureKelvin) noexcept;

[[nodiscard]] HydrostaticState descend(HydrostaticState state, double outerRadiusMeters,
                                       double innerRadiusMeters) noexcept;

} // namespace derivean::simulation::interior
