#pragma once

namespace derivean::simulation::planet {

// Mean reference sphere, rounded to the nearest kilometre (see docs/credits.md).
inline constexpr double planetReferenceRadiusMeters = 6'371'000.0;

// Wang et al. (2018), section 4.1. Scenario geometry for a differentiated Earth.
inline constexpr double liquidCoreRadiusMeters = 3'480'000.0;

// Monteux et al. (2016), figure 3 hot-core case. Temperature on the
// metal side of the interface. No temperature at the centre is inferred.
inline constexpr double initialCoreBoundaryTemperatureKelvin = 7000.0;

} // namespace derivean::simulation::planet
