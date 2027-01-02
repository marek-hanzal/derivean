#pragma once

#include "solar-eclipse/schema/SolarDiscOccultation.hpp"
#include "time/schema/SimulationClock.hpp"

namespace derivean::simulation::astronomy {

// Deterministic prediction of the next local solar eclipse visible from a fixed planet-surface direction.
struct LocalSolarEclipseEvent {
    bool found = false;
    SolarDiscOccultationKind kind = SolarDiscOccultationKind::None;
    time::SimulationClock maximumClock{};
    time::SimulationClock secondContactClock{};
    time::SimulationClock thirdContactClock{};
    double elapsedToMaximumSeconds = 0.0;
    double maximumObscuredSolarDiscFraction = 0.0;
    double solarElevationRadiansAtMaximum = 0.0;
};

} // namespace derivean::simulation::astronomy
