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

// Canonical deterministic macro-step quantum for multi-scale deep-time evolution:
// - >= 1,000 Julian years (1 ky) -> exact 1,000-year geological quantum (1ky = 1, 100ky = 100, 1My = 1,000;
//   ensures bit-identical planetary evolution across 1ky/s, 100ky/s, 1My/s, and frame-step budgets)
// - >= 1/12 Julian year -> exact 1/12 year (~30.4375 d) seasonal quantum (1y = 12, 10y = 120, 100y = 1,200)
// - > 1 day -> exact 1-day (86,400 s) quantum
// - > 6 hours -> exact 6-hour (21,600 s) diurnal-resolved quantum (1d = 4)
// - <= 6 hours -> exact remaining interval as one continuous phase-aware arc.
double computeCanonicalMacroStepQuantumSeconds(
    const PlanetaryOrbitConfiguration& configuration,
    double remainingSeconds
) noexcept;

} // namespace derivean::simulation::astronomy
