#pragma once

#include "astronomy/schema/PlanetaryAstronomyState.hpp"
#include "astronomy/schema/PlanetaryOrbitConfiguration.hpp"
#include "time/schema/SimulationClock.hpp"

namespace derivean::simulation::astronomy {

struct PlanetSkyAstronomyState;

// Evaluates continuous Faint Young Sun luminosity (Gough 1981), continuous analytical Earth-Moon
// tidal spin-down conserving total Earth-Moon angular momentum (Darwin 1879; Goldreich & Soter 1966;
// Farhat et al. 2022), and exact ECEF subsolar direction with axial obliquity (Berger 1978; USNO).
// The SimulationClock overload preserves full sub-tick angular resolution at 1 My, 9 My, and 4.5 Gyr+ (#132).
PlanetaryAstronomyState evaluatePlanetaryAstronomy(const PlanetaryOrbitConfiguration& configuration,
                                                   const time::SimulationClock& elapsedSimulationClock) noexcept;

PlanetaryAstronomyState evaluatePlanetaryAstronomy(const PlanetaryOrbitConfiguration& configuration,
                                                   double elapsedSimulationSeconds) noexcept;

[[nodiscard]] PlanetSkyAstronomyState evaluatePlanetSkyAstronomy(
    const PlanetaryOrbitConfiguration& configuration, const time::SimulationClock& elapsedSimulationClock) noexcept;

} // namespace derivean::simulation::astronomy
