#pragma once

#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::planet {

// Use binary boundaries so each change of scale is exactly representable.
// See the resolution and stability checks in docs/architecture.md.
[[nodiscard]] inline double thermalIntervalSeconds(time::SimulationClock anchor) noexcept {
    const double seconds = time::normalizeSimulationClock(anchor).epochSeconds;
    // Resolve the early radiation and overturn transient. This only
    // controls quadrature. All physical laws remain active at every age.
    const int subdivisionBits = seconds < 0x1p32 ? 8 : 4;
    return std::ldexp(1., std::clamp(std::ilogb(std::max(1., seconds)) - subdivisionBits, 20, 48));
}

[[nodiscard]] inline time::SimulationClock nextThermalAnchor(time::SimulationClock anchor) noexcept {
    const auto next = time::advanceSimulationClock(anchor, thermalIntervalSeconds(anchor));
    // End an interval at the calibration boundary of the stellar forcing.
    if (time::compareSimulationClocks(anchor, chronology::planetGenerationEnd) < 0 &&
        time::compareSimulationClocks(next, chronology::planetGenerationEnd) > 0) {
        return chronology::planetGenerationEnd;
    }
    return next;
}

[[nodiscard]] inline bool validThermalInterval(time::SimulationClock anchor, time::SimulationClock clock) noexcept {
    if (!time::isFiniteSimulationClock(anchor) || !time::isFiniteSimulationClock(clock) ||
        time::compareSimulationClocks(anchor, {}) < 0 || time::compareSimulationClocks(anchor, clock) > 0) {
        return false;
    }
    const auto normal = time::normalizeSimulationClock(anchor);
    const auto origin = time::compareSimulationClocks(anchor, chronology::planetGenerationEnd) < 0
                            ? time::SimulationClock{}
                            : chronology::planetGenerationEnd;
    const double duration = thermalIntervalSeconds(anchor);
    return normal.localSeconds == 0. &&
           std::fmod(normal.epochSeconds, duration) == std::fmod(origin.epochSeconds, duration) &&
           time::compareSimulationClocks(clock, nextThermalAnchor(anchor)) < 0;
}

} // namespace derivean::simulation::planet
