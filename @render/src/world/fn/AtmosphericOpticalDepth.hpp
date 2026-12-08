#pragma once

#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::render::world {

// Standard sea-level Earth surface pressure [Pa], isothermal Rayleigh scale height [m]
// (Bruneton & Neyret 2008; Nishita et al. 1993), and 1 AU total solar irradiance [W/m^2] (Kopp & Lean 2011).
inline constexpr double standardEarthSurfacePressurePascals = 101325.0;
inline constexpr double referenceAtmosphericScaleHeightMeters = 8400.0;
inline constexpr double referenceOneAuSolarIrradianceWattsPerSquareMeter = 1361.0;

// Sea-level RGB Rayleigh scattering coefficients [m^-1] at effective wavelengths (680, 550, 440 nm),
// yielding 1-bar vertical optical depths {0.04872, 0.11340, 0.27804} (Bruneton & Neyret 2008).
inline constexpr std::array<double, 3> seaLevelRayleighScatteringPerMeter = {5.8e-6, 1.35e-5, 3.31e-5};

// Clear-atmosphere 1-bar Mie aerosol zenith optical depth at 550 nm and Angstrom spectral scaling
// across R/G/B (yielding 1-bar zenith tau_Mie = {0.01968, 0.02400, 0.02976}).
inline constexpr double baselineAerosolOpticalDepthAtOneBar = 0.024;
inline constexpr std::array<double, 3> aerosolSpectralScaling = {0.82, 1.0, 1.24};

// 1-bar Chappuis-band column ozone zenith optical depth (~300 Dobson Units, dimensionless).
inline constexpr std::array<double, 3> ozoneChappuisOpticalDepthAtOneBar = {0.022, 0.036, 0.002};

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

// Altitude-attenuated atmospheric column optical-depth scale above the active camera for observer
// solar refraction: (P / 101,325 Pa) * exp(-max(cameraAltitudeMeters, 0) / H_Rayleigh), zero in orbit or vacuum.
[[nodiscard]] inline double computeCameraAtmosphericColumnScale(
    double surfaceAtmosphericPressurePascals,
    double cameraAltitudeMeters,
    bool isOrbitalGlobeView
) noexcept {
    if (isOrbitalGlobeView || surfaceAtmosphericPressurePascals <= 0.0) {
        return 0.0;
    }
    const double surfaceOpticalDepthScale =
        computeSurfaceAtmosphericOpticalDepthScale(surfaceAtmosphericPressurePascals);
    const double clampedAltitudeMeters = std::max(0.0, cameraAltitudeMeters);
    const double altitudeColumnFraction = std::exp(-clampedAltitudeMeters / referenceAtmosphericScaleHeightMeters);
    return std::max(0.0, surfaceOpticalDepthScale * altitudeColumnFraction);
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
