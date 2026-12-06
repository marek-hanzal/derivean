#pragma once

#include "astronomy/type/PlanetaryAstronomyState.hpp"
#include "astronomy/type/PlanetaryOrbitConfiguration.hpp"
#include "math/type/Vector3Double.hpp"

namespace derivean::simulation::astronomy {

// Evaluates continuous Faint Young Sun luminosity (Gough 1981), continuous analytical Earth-Moon
// tidal spin-down conserving total Earth-Moon angular momentum (Darwin 1879; Goldreich & Soter 1966;
// Farhat et al. 2022), and exact ECEF subsolar direction with axial obliquity (Berger 1978).
PlanetaryAstronomyState evaluatePlanetaryAstronomy(
    const PlanetaryOrbitConfiguration& configuration,
    double elapsedSimulationSeconds
) noexcept;

// Instantaneous top-of-atmosphere absorbed solar flux [W/m^2]: (1 - albedo) * S * max(0, n . s).
double computeInstantaneousAbsorbedSolarFluxWattsPerSquareMeter(
    const math::Vector3Double& unitSurfaceNormal,
    const math::Vector3Double& sunDirectionUnit,
    double solarConstantWattsPerSquareMeter,
    double surfaceAlbedo
) noexcept;

// Exact Milankovitch daily-mean absorbed solar flux [W/m^2] at latitude sine sinLat and solar
// declination delta (Berger 1978 eq. 1), smoothly handling normal day/night, polar day, and polar night.
double computeDailyMeanAbsorbedSolarFluxWattsPerSquareMeter(
    double latitudeSine,
    double solarDeclinationRadians,
    double solarConstantWattsPerSquareMeter,
    double surfaceAlbedo
) noexcept;

// Evaluates absorbed solar flux [W/m^2] averaged over [startElapsedSeconds, startElapsedSeconds + deltaSeconds]:
// instantaneous midpoint evaluation for short live steps (<= 300 s), and Gauss-Legendre seasonal integration
// of Berger (1978) daily-mean insolation for multi-hour, multi-day, and multi-year deep-time jumps.
double computeIntervalAbsorbedSolarFluxWattsPerSquareMeter(
    const PlanetaryOrbitConfiguration& configuration,
    const math::Vector3Double& unitSurfaceNormal,
    double startElapsedSeconds,
    double deltaSeconds,
    double surfaceAlbedo
) noexcept;

} // namespace derivean::simulation::astronomy
