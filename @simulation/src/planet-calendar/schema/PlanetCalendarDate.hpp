#pragma once

#include <cstdint>

namespace derivean::simulation::chronology {

struct PlanetCalendarDate {
    std::int64_t year;
    unsigned month;
    unsigned dayOfMonth;
    int secondOfDay;
};

} // namespace derivean::simulation::chronology
