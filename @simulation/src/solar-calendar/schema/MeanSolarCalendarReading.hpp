#pragma once

#include <cstdint>

namespace derivean::simulation::astronomy {

struct MeanSolarCalendarReading {
    std::int64_t dayNumber;
    int secondOfDay;
};

} // namespace derivean::simulation::astronomy
