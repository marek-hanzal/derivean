#pragma once

#include "astronomy/type/PlanetaryAstronomyState.hpp"
#include "astronomy/type/PlanetaryOrbitConfiguration.hpp"
#include "astronomy/type/SolarIntervalArcParameters.hpp"
#include "math/type/Vector3Double.hpp"

namespace derivean::simulation::astronomy {

// Evaluates continuous Faint Young Sun luminosity (Gough 1981), continuous analytical Earth-Moon
// tidal spin-down conserving total Earth-Moon angular momentum (Darwin 1879; Goldreich & Soter 1966;
// Farhat et al. 2022), and exact ECEF subsolar direction with axial obliquity (Berger 1978; USNO).
PlanetaryAstronomyState evaluatePlanetaryAstronomy(
    const PlanetaryOrbitConfiguration& configuration,
    double elapsedSimulationSeconds
) noexcept;

// Computes exact FP64 continuous phase-aware solar arc parameters over [startElapsedSeconds, startElapsedSeconds + deltaSeconds].
SolarIntervalArcParameters computeSolarIntervalArcParameters(
    const PlanetaryOrbitConfiguration& configuration,
    double startElapsedSeconds,
    double deltaSeconds
) noexcept;

// Canonical deterministic macro-step quantum for multi-scale deep-time evolution:
// - >= 1/12 orbital year -> exact 1/12 year (~30.4375 d) seasonal quantum (1y = 12, 10y = 120)
// - > 6 hours -> exact 6-hour (21,600 s) diurnal-resolved quantum (1d = 4)
// - <= 6 hours -> exact remaining interval as one continuous phase-aware arc.
double computeCanonicalMacroStepQuantumSeconds(
    const PlanetaryOrbitConfiguration& configuration,
    double remainingSeconds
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

// Continuous phase-aware top-of-atmosphere INCIDENT solar flux [W/m^2] (before surface albedo)
// averaged over [startElapsedSeconds, startElapsedSeconds + deltaSeconds] with zero branch discontinuities (#80).
double computeIntervalIncidentSolarFluxWattsPerSquareMeter(
    const PlanetaryOrbitConfiguration& configuration,
    const math::Vector3Double& unitSurfaceNormal,
    double startElapsedSeconds,
    double deltaSeconds
) noexcept;

// Continuous phase-aware ABSORBED solar flux [W/m^2] = (1 - albedo) * incidentFlux over
// [startElapsedSeconds, startElapsedSeconds + deltaSeconds] (zero 300 s cutoff discontinuity, #80).
double computeIntervalAbsorbedSolarFluxWattsPerSquareMeter(
    const PlanetaryOrbitConfiguration& configuration,
    const math::Vector3Double& unitSurfaceNormal,
    double startElapsedSeconds,
    double deltaSeconds,
    double surfaceAlbedo
) noexcept;

} // namespace derivean::simulation::astronomy
