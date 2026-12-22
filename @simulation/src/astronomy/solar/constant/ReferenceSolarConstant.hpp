#pragma once

namespace derivean::simulation::astronomy {

// Present-day total solar irradiance at 1 AU [W/m^2] (Kopp & Lean 2011; IAU 2015 Resolution B3; docs/credits.md).
inline constexpr double referencePresentSolarConstantWattsPerSquareMeter = 1361.0;

// Gough (1981) main-sequence solar luminosity model normalized-age validity clamp [0.0, 1.5] (0..6.85 Gyr).
inline constexpr double minimumGoughNormalizedSolarAge = 0.0;
inline constexpr double maximumGoughNormalizedSolarAge = 1.5;

} // namespace derivean::simulation::astronomy
