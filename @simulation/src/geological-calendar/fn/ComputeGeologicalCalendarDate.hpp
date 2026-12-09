#pragma once

#include "geological-calendar/schema/GeologicalCalendarDate.hpp"
#include "time/type/SimulationClock.hpp"

namespace derivean::simulation::chronology {

// The month and date follow the Sun's equinox-relative ecliptic longitude in (-pi, pi].
[[nodiscard]] GeologicalCalendarDate computeGeologicalCalendarDate(
    const time::SimulationClock& ageSinceImpact, double wrappedSolarLongitudeRadians
) noexcept;

} // namespace derivean::simulation::chronology
