#pragma once

#include "astronomy/type/PlanetaryAstronomyState.hpp"
#include "astronomy/type/PlanetaryOrbitConfiguration.hpp"
#include "astronomy/type/SolarIntervalArcParameters.hpp"

namespace derivean::simulation::astronomy {

// Evaluates continuous Faint Young Sun luminosity (Gough 1981), continuous analytical Earth-Moon
// tidal spin-down conserving total Earth-Moon angular momentum (Darwin 1879; Goldreich & Soter 1966;
// Farhat et al. 2022), and exact ECEF subsolar direction with axial obliquity (Berger 1978; USNO).
PlanetaryAstronomyState evaluatePlanetaryAstronomy(
    const PlanetaryOrbitConfiguration& configuration,
    double elapsedSimulationSeconds
) noexcept;

// Computes exact FP64 continuous phase-aware solar arc parameters over [startElapsedSeconds, startElapsedSeconds + deltaSeconds]
// for GPU solar insolation dispatch (SolarInsolationCommon.slang).
SolarIntervalArcParameters computeSolarIntervalArcParameters(
    const PlanetaryOrbitConfiguration& configuration,
    double startElapsedSeconds,
    double deltaSeconds
) noexcept;

// Canonical rate-independent macro-step quantum for multi-scale deep-time evolution starting at
// elapsedSimulationSeconds over remainingSeconds:
// - < 1/12 Julian year (1 month): exact 1 d (86,400 s) for > 1 d, 6 h (21,600 s) for > 6 h, else exact remainder
// - [0, 100 y) epoch: exact 1/12 Julian year (~30.4375 d) seasonal & early-Hadean nucleation quantum (100y = 1,200)
// - [100 y, 10 ky) epoch: exact 100-year geological quantum when >= 100 y remains (else 1-month seasonal quantum)
// - [10 ky, +inf) epoch: exact 1,000-year deep-time quantum when >= 1 ky remains (else 100 y / 1 mo).
double computeCanonicalMacroStepQuantumSeconds(
    const PlanetaryOrbitConfiguration& configuration,
    double elapsedSimulationSeconds,
    double remainingSeconds
) noexcept;

// Canonical step quantum for continuous Orbital Globe Time-Warp at elapsedSimulationSeconds:
// - Geological warp tier (>= 100 y/s: 100y/s, 1ky/s, 100ky/s, 1My/s) shares ONE strictly rate-independent
//   epoch-aligned schedule ([0, 100 y) -> 1 mo, [100 y, 10 ky) -> 100 y, [10 ky, +inf) -> 1 ky) so display
//   warp speed only paces time accumulation and never alters the physical integrator step sequence.
// - Seasonal warp tier ([1 mo/s, 100 y/s): 1mo/s, 1y/s, 10y/s) uses exact 1-month seasonal quanta.
// - Diurnal warp tier (< 1 mo/s: 1d/s) uses diurnal-resolved 6-hour quanta.
double computeCanonicalContinuousWarpQuantumSeconds(
    const PlanetaryOrbitConfiguration& configuration,
    double elapsedSimulationSeconds,
    double warpRateSecondsPerRealSecond
) noexcept;

} // namespace derivean::simulation::astronomy
