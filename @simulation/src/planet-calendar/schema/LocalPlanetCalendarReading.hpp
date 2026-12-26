#pragma once

#include "planet-calendar/schema/PlanetCalendarDate.hpp"

namespace derivean::simulation::chronology {

struct LocalPlanetCalendarReading {
    PlanetCalendarDate localDate{};
    int utcOffsetHours = 0;
};

} // namespace derivean::simulation::chronology
