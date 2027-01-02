#pragma once

#include "lunar-eclipse/schema/LunarEclipseKind.hpp"
#include "time/schema/SimulationClock.hpp"

namespace derivean::simulation::astronomy {

// Deterministic prediction of the next lunar eclipse visible above the horizon (including moonrise/moonset overlap)
// from a fixed planet-surface direction.
struct LocalLunarEclipseEvent {
    bool found = false;
    bool hasUmbralContacts = false;
    LunarEclipseKind kind = LunarEclipseKind::None;
    time::SimulationClock maximumClock{};
    time::SimulationClock umbralStartClock{};
    time::SimulationClock umbralEndClock{};
    double elapsedToMaximumSeconds = 0.0;
    double lunarElevationRadiansAtMaximum = 0.0;
    double maximumVisibleLunarElevationRadians = 0.0;
};

} // namespace derivean::simulation::astronomy
