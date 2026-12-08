#pragma once


namespace derivean::render::world {

// Standard sea-level Earth surface pressure [Pa], isothermal Rayleigh scale height [m]
// (Bruneton & Neyret 2008; Nishita et al. 1993), and 1 AU total solar irradiance [W/m^2] (Kopp & Lean 2011).
inline constexpr double standardEarthSurfacePressurePascals = 101325.0;
inline constexpr double referenceAtmosphericScaleHeightMeters = 8400.0;
inline constexpr double referenceOneAuSolarIrradianceWattsPerSquareMeter = 1361.0;

// Dimensionless surface atmospheric optical-depth scale relative to 1-bar Earth (P / 101,325 Pa).
// Returns exact 0.0 in vacuum (P <= 0 Pa) so Beer-Lambert solar transmittance is identically 1.0
// and atmospheric scattering, refraction, and night airglow vanish continuously at zero pressure.
[[nodiscard]] inline double computeSurfaceAtmosphericOpticalDepthScale(
    double surfaceAtmosphericPressurePascals
) noexcept {
    if (surfaceAtmosphericPressurePascals <= 0.0) {
        return 0.0;
    }
    return surfaceAtmosphericPressurePascals / standardEarthSurfacePressurePascals;
}

// Dimensionless authoritative solar irradiance scale relative to 1 AU present Sun (1361 W/m^2, Kopp & Lean 2011).
// Returns exact 0.0 when authoritative solar irradiance is <= 0 W/m^2 so sky and terrain share one light source.
[[nodiscard]] inline double computeAuthoritativeSolarIrradianceScale(
    double solarConstantWattsPerSquareMeter
) noexcept {
    if (solarConstantWattsPerSquareMeter <= 0.0) {
        return 0.0;
    }
    return solarConstantWattsPerSquareMeter / referenceOneAuSolarIrradianceWattsPerSquareMeter;
}

} // namespace derivean::render::world
