#pragma once

#include <cstdint>

namespace derivean::simulation::chronology {

struct GeologicalCalendarDate {
    std::int64_t yearSinceImpact;
    unsigned month;
    unsigned dayOfMonth;
};

} // namespace derivean::simulation::chronology
