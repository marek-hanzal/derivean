#pragma once

#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "time/fn/SimulationClockOperations.hpp"

namespace derivean::simulation::chronology {

[[nodiscard]] inline bool reachedReferenceEpoch(const time::SimulationClock& confirmed) noexcept {
    return time::isFiniteSimulationClock(confirmed) &&
           time::compareSimulationClocks(confirmed, planetGenerationEnd) >= 0;
}

} // namespace derivean::simulation::chronology
