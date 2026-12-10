#pragma once

#include "astronomy/type/PlanetaryOrbitConfiguration.hpp"
#include "time/type/SimulationClock.hpp"

namespace derivean::simulation::astronomy {

// Epoch-transition tolerance [s] derived directly from SimulationClock precision (Knuth 1997; Higham 2002)
// so exact boundary hits snap while sub-second live micro-steps (e.g. 1/60 s) are never swallowed (#132).
double computeEpochTransitionToleranceSeconds(const time::SimulationClock& elapsedSimulationClock,
                                              double epochBoundarySeconds) noexcept;

// Step-alignment / quantum-snap tolerance [s] derived from SimulationClock resolution and bounded FP64
// frame-credit accumulation error (Higham 2002) shared across macro-step and orbital-warp schedulers (#132).
double computeStepAlignmentToleranceSeconds(const time::SimulationClock& elapsedSimulationClock,
                                            double referenceDurationSeconds) noexcept;

// Canonical rate-independent geological epoch quantum at elapsedSimulationClock:
// - [0, 100 y) epoch: exact 1/12 Julian year (~30.4375 d), clamped cleanly to the 100 y boundary
// - [100 y, 10 ky) epoch: exact 100 Julian years, clamped cleanly to the 10 ky boundary
// - [10 ky, +inf) epoch: exact 1,000 Julian years.
double computeCanonicalGeologicalEpochQuantumSeconds(const time::SimulationClock& elapsedSimulationClock) noexcept;

double computeCanonicalGeologicalEpochQuantumSeconds(double elapsedSimulationSeconds) noexcept;

// Canonical exact-drain macro-step quantum for synchronous jumps (dispatchRadiativeTimeJump) starting
// at elapsedSimulationClock over remainingSeconds:
// - < 1/12 Julian year (1 month): exact 1 d (86,400 s) for > 1 d, 6 h (21,600 s) for > 6 h, else exact remainder
// - >= geological epoch quantum: uses computeCanonicalGeologicalEpochQuantumSeconds(elapsedSimulationClock)
// - sub-quantum synchronous spans (< epoch quantum): falls back to 100 y (if >= 100 y) or 1 mo so
//   synchronous jumps always drain remainingSeconds to zero.
double computeCanonicalMacroStepQuantumSeconds(const PlanetaryOrbitConfiguration& configuration,
                                               const time::SimulationClock& elapsedSimulationClock,
                                               double remainingSeconds) noexcept;

double computeCanonicalMacroStepQuantumSeconds(const PlanetaryOrbitConfiguration& configuration,
                                               double elapsedSimulationSeconds, double remainingSeconds) noexcept;

} // namespace derivean::simulation::astronomy
