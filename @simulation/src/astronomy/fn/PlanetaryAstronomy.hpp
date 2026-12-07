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

// Returns true when durationSeconds belongs to the geological deep-time tier (>= 100 Julian years).
bool isGeologicalWarpDurationSeconds(
    double durationSeconds
) noexcept;

// Canonical rate-independent geological epoch quantum at elapsedSimulationSeconds:
// - [0, 100 y) epoch: exact 1/12 Julian year (~30.4375 d), clamped cleanly to the 100 y boundary
// - [100 y, 10 ky) epoch: exact 100 Julian years, clamped cleanly to the 10 ky boundary
// - [10 ky, +inf) epoch: exact 1,000 Julian years.
double computeCanonicalGeologicalEpochQuantumSeconds(
    double elapsedSimulationSeconds
) noexcept;

// Canonical exact-drain macro-step quantum for synchronous jumps (dispatchRadiativeTimeJump) starting
// at elapsedSimulationSeconds over remainingSeconds:
// - < 1/12 Julian year (1 month): exact 1 d (86,400 s) for > 1 d, 6 h (21,600 s) for > 6 h, else exact remainder
// - >= geological epoch quantum: uses computeCanonicalGeologicalEpochQuantumSeconds(elapsedSimulationSeconds)
// - sub-quantum synchronous spans (< epoch quantum): falls back to 100 y (if >= 100 y) or 1 mo so
//   synchronous jumps always drain remainingSeconds to zero.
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

// Unified Orbital Globe Time-Warp step selector for both continuous warp rates and discrete orbital jumps.
// Returns 0.0 when an active continuous warp or a geological-tier pending request (isPendingWarpGeological)
// holds less than one full canonical epoch quantum in pendingWarpSeconds so sub-quantum credits (including
// remainders left after clamping a geological request across the 100 y or 10 ky epoch boundary) accumulate
// cleanly in pendingOrbitalWarpSeconds without ever dropping into seasonal 1-month steps (#97).
double computeCanonicalOrbitalWarpStepQuantumSeconds(
    const PlanetaryOrbitConfiguration& configuration,
    double elapsedSimulationSeconds,
    double pendingWarpSeconds,
    double warpRateSecondsPerRealSecond,
    bool isPendingWarpGeological
) noexcept;

} // namespace derivean::simulation::astronomy
