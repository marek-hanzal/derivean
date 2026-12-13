#pragma once

namespace derivean::simulation::planet {

// Lebrun et al. (2013), Table 1, adapted to the fixed-volume scenario.
// See the dry silicate contract for the zero, units and pressure-work limits.
inline constexpr double silicateHeatCapacityJoulesPerKilogramKelvin = 1000.;
inline constexpr double silicateFusionEnergyJoulesPerKilogram = 400'000.;

} // namespace derivean::simulation::planet
