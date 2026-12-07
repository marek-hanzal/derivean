#pragma once

#include "astronomy/type/PlanetaryAstronomyState.hpp"
#include "astronomy/type/PlanetaryOrbitConfiguration.hpp"
#include "astronomy/type/SolarIntervalArcParameters.hpp"
#include "time/type/SimulationClock.hpp"

namespace derivean::simulation::astronomy {

// Evaluates continuous Faint Young Sun luminosity (Gough 1981), continuous analytical Earth-Moon
// tidal spin-down conserving total Earth-Moon angular momentum (Darwin 1879; Goldreich & Soter 1966;
// Farhat et al. 2022), and exact ECEF subsolar direction with axial obliquity (Berger 1978; USNO).
// The SimulationClock overload preserves full sub-tick angular resolution at 1 My, 9 My, and 4.5 Gyr+ (#132).
PlanetaryAstronomyState evaluatePlanetaryAstronomy(
    const PlanetaryOrbitConfiguration& configuration,
    const time::SimulationClock& elapsedSimulationClock
) noexcept;

PlanetaryAstronomyState evaluatePlanetaryAstronomy(
    const PlanetaryOrbitConfiguration& configuration,
    double elapsedSimulationSeconds
) noexcept;

// Computes exact FP64 continuous phase-aware solar arc parameters over [startElapsedClock, startElapsedClock + deltaSeconds]
// for GPU solar insolation dispatch (SolarInsolationCommon.slang).
SolarIntervalArcParameters computeSolarIntervalArcParameters(
    const PlanetaryOrbitConfiguration& configuration,
    const time::SimulationClock& startElapsedClock,
    double deltaSeconds
) noexcept;

SolarIntervalArcParameters computeSolarIntervalArcParameters(
    const PlanetaryOrbitConfiguration& configuration,
    double startElapsedSeconds,
    double deltaSeconds
) noexcept;

// Epoch-transition tolerance [s] derived directly from SimulationClock precision (Knuth 1997; Higham 2002)
// so exact boundary hits snap while sub-second live micro-steps (e.g. 1/60 s) are never swallowed (#132).
double computeEpochTransitionToleranceSeconds(
    const time::SimulationClock& elapsedSimulationClock,
    double epochBoundarySeconds
) noexcept;

// Step-alignment / quantum-snap tolerance [s] derived from SimulationClock resolution and bounded FP64
// frame-credit accumulation error (Higham 2002) shared across macro-step and orbital-warp schedulers (#132).
double computeStepAlignmentToleranceSeconds(
    const time::SimulationClock& elapsedSimulationClock,
    double referenceDurationSeconds
) noexcept;

// Returns true when durationSeconds belongs to the geological deep-time tier (>= 100 Julian years).
bool isGeologicalWarpDurationSeconds(
    double durationSeconds
) noexcept;

// Canonical rate-independent geological epoch quantum at elapsedSimulationClock:
// - [0, 100 y) epoch: exact 1/12 Julian year (~30.4375 d), clamped cleanly to the 100 y boundary
// - [100 y, 10 ky) epoch: exact 100 Julian years, clamped cleanly to the 10 ky boundary
// - [10 ky, +inf) epoch: exact 1,000 Julian years.
double computeCanonicalGeologicalEpochQuantumSeconds(
    const time::SimulationClock& elapsedSimulationClock
) noexcept;

double computeCanonicalGeologicalEpochQuantumSeconds(
    double elapsedSimulationSeconds
) noexcept;

// Canonical exact-drain macro-step quantum for synchronous jumps (dispatchRadiativeTimeJump) starting
// at elapsedSimulationClock over remainingSeconds:
// - < 1/12 Julian year (1 month): exact 1 d (86,400 s) for > 1 d, 6 h (21,600 s) for > 6 h, else exact remainder
// - >= geological epoch quantum: uses computeCanonicalGeologicalEpochQuantumSeconds(elapsedSimulationClock)
// - sub-quantum synchronous spans (< epoch quantum): falls back to 100 y (if >= 100 y) or 1 mo so
//   synchronous jumps always drain remainingSeconds to zero.
double computeCanonicalMacroStepQuantumSeconds(
    const PlanetaryOrbitConfiguration& configuration,
    const time::SimulationClock& elapsedSimulationClock,
    double remainingSeconds
) noexcept;

double computeCanonicalMacroStepQuantumSeconds(
    const PlanetaryOrbitConfiguration& configuration,
    double elapsedSimulationSeconds,
    double remainingSeconds
) noexcept;

// Canonical step quantum for continuous Orbital Globe Time-Warp at elapsedSimulationClock:
// - Geological warp tier (>= 100 y/s: 100y/s, 1ky/s, 100ky/s, 1My/s) shares ONE strictly rate-independent
//   epoch-aligned schedule ([0, 100 y) -> 1 mo, [100 y, 10 ky) -> 100 y, [10 ky, +inf) -> 1 ky) so display
//   warp speed only paces time accumulation and never alters the physical step sequence.
// - Seasonal warp tier ([1 mo/s, 100 y/s): 1mo/s, 1y/s, 10y/s) uses exact 1-month seasonal quanta.
// - Diurnal warp tier (< 1 mo/s: 1d/s) uses diurnal-resolved 6-hour quanta.
double computeCanonicalContinuousWarpQuantumSeconds(
    const PlanetaryOrbitConfiguration& configuration,
    const time::SimulationClock& elapsedSimulationClock,
    double warpRateSecondsPerRealSecond
) noexcept;

double computeCanonicalContinuousWarpQuantumSeconds(
    const PlanetaryOrbitConfiguration& configuration,
    double elapsedSimulationSeconds,
    double warpRateSecondsPerRealSecond
) noexcept;

// Unified Orbital Globe Time-Warp step selector for both continuous warp rates and discrete orbital jumps.
// Geological-tier pending requests (isPendingWarpGeological) take precedence over lower-tier stored warp
// rates (e.g. a discrete +100 y jump queued while paused with seasonal 1 y/s selected) so queued geological
// jumps and boundary-clamped remainders always obey the canonical epoch-aligned schedule without ever
// dropping into seasonal 1-month or diurnal 6-hour steps (#97).
double computeCanonicalOrbitalWarpStepQuantumSeconds(
    const PlanetaryOrbitConfiguration& configuration,
    const time::SimulationClock& elapsedSimulationClock,
    double pendingWarpSeconds,
    double warpRateSecondsPerRealSecond,
    bool isPendingWarpGeological
) noexcept;

double computeCanonicalOrbitalWarpStepQuantumSeconds(
    const PlanetaryOrbitConfiguration& configuration,
    double elapsedSimulationSeconds,
    double pendingWarpSeconds,
    double warpRateSecondsPerRealSecond,
    bool isPendingWarpGeological
) noexcept;

} // namespace derivean::simulation::astronomy
