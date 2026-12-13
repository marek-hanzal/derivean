#pragma once

namespace derivean::render::world {

// Dimensionless authoritative solar irradiance scale relative to 1 AU present Sun (1361 W/m^2, Kopp & Lean 2011).
// Returns exact 0.0 when authoritative solar irradiance is <= 0 W/m^2 so sky and terrain share one light source.
[[nodiscard]] inline double computeAuthoritativeSolarIrradianceScale(double irradianceWattsPerSquareMeter) noexcept {
    if (irradianceWattsPerSquareMeter <= 0.0) {
        return 0.0;
    }
    constexpr double referenceSolarIrradianceWattsPerSquareMeter = 1361.0;
    return irradianceWattsPerSquareMeter / referenceSolarIrradianceWattsPerSquareMeter;
}

} // namespace derivean::render::world
