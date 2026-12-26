#pragma once

#include <string>

namespace derivean::application::ui {

struct PlanetaryClockHudReading {
    std::string hudPillLabel;
    std::string inspectorLocalTimeLabel;
    std::string inspectorCalendarLabel;
    std::string inspectorDayLengthLabel;
    int utcOffsetHours = 0;
    bool calendarActive = false;
};

} // namespace derivean::application::ui
