#pragma once

#include "planet-chronology/constant/GeologicalEonBoundaries.hpp"
#include "planet-chronology/schema/GeologicalEon.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <cmath>
#include <string_view>

namespace derivean::simulation::chronology {

[[nodiscard]] constexpr GeologicalEon classifyGeologicalEon(const time::SimulationClock& elapsedClock) noexcept {
    if (time::compareSimulationClocks(elapsedClock, archeanStartClock) < 0) {
        return GeologicalEon::Hadean;
    }
    if (time::compareSimulationClocks(elapsedClock, proterozoicStartClock) < 0) {
        return GeologicalEon::Archean;
    }
    if (time::compareSimulationClocks(elapsedClock, phanerozoicStartClock) < 0) {
        return GeologicalEon::Proterozoic;
    }
    return GeologicalEon::Phanerozoic;
}

[[nodiscard]] constexpr std::string_view geologicalEonName(GeologicalEon eon) noexcept {
    switch (eon) {
        case GeologicalEon::Hadean:
            return "Hadean";
        case GeologicalEon::Archean:
            return "Archean";
        case GeologicalEon::Proterozoic:
            return "Proterozoic";
        case GeologicalEon::Phanerozoic:
            return "Phanerozoic";
    }
    return "Hadean";
}

[[nodiscard]] inline double computePlanetGenerationProgressFraction(const time::SimulationClock& elapsedClock) noexcept {
    if (time::compareSimulationClocks(elapsedClock, {}) <= 0) {
        return 0.0;
    }
    if (time::compareSimulationClocks(elapsedClock, planetGenerationEnd) >= 0) {
        return 1.0;
    }
    const double fraction = time::toTotalSeconds(elapsedClock) / planetGenerationEnd.epochSeconds;
    // Never report exact 1.0 while elapsedClock is strictly before planetGenerationEnd (double rounding near 4.5 Gyr).
    return std::clamp(fraction, 0.0, std::nextafter(1.0, 0.0));
}

} // namespace derivean::simulation::chronology
