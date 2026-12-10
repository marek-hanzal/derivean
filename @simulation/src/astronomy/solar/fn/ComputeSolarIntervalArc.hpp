#pragma once

#include "astronomy/type/PlanetaryOrbitConfiguration.hpp"
#include "astronomy/type/SolarIntervalArcParameters.hpp"
#include "time/type/SimulationClock.hpp"

namespace derivean::simulation::astronomy {

// Computes exact FP64 continuous phase-aware solar arc parameters over [startElapsedClock, startElapsedClock +
// deltaSeconds] for GPU solar insolation dispatch (SolarArcInsolation.slang).
SolarIntervalArcParameters computeSolarIntervalArcParameters(const PlanetaryOrbitConfiguration& configuration,
                                                             const time::SimulationClock& startElapsedClock,
                                                             double deltaSeconds) noexcept;

SolarIntervalArcParameters computeSolarIntervalArcParameters(const PlanetaryOrbitConfiguration& configuration,
                                                             double startElapsedSeconds, double deltaSeconds) noexcept;

} // namespace derivean::simulation::astronomy
