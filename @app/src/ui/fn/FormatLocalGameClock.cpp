#include "ui/fn/FormatLocalGameClock.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>

namespace derivean::application::ui {

std::string formatLocalGameClock(
    const simulation::astronomy::DoubleDoubleValue& elapsedMeanSolarDays,
    double longitudeDegrees
) {
    constexpr std::array monthNames{
        "Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"
    };
    constexpr int hoursPerDay = 24;
    constexpr int minutesPerHour = 60;
    constexpr int minutesPerDay = hoursPerDay * minutesPerHour;
    constexpr double degreesPerHour = 360.0 / hoursPerDay;
    constexpr double maximumExactDayNumber = 0x1p53;

    if (!std::isfinite(longitudeDegrees)) {
        return {};
    }
    const int zoneHours = static_cast<int>(std::lround(
        std::clamp(longitudeDegrees, -180.0, 180.0) / degreesPerHour
    ));
    // Remove whole days before adding the low part, which holds live ticks at geological ages.
    const double epochDays = std::floor(elapsedMeanSolarDays.highPart);
    const double remainingDays = (elapsedMeanSolarDays.highPart - epochDays) + elapsedMeanSolarDays.lowPart;

    // The J2000 calendar convention starts at noon. Keep the original display's minute tolerance
    // and apply it before splitting out the date so a rounded midnight gets the matching date.
    constexpr double minuteBoundaryTolerance = 1.0e-6;
    const double localMinutes = std::floor(
        remainingDays * minutesPerDay + (12 + zoneHours) * minutesPerHour + minuteBoundaryTolerance
    );
    const double localDays = std::floor(localMinutes / minutesPerDay);
    const double dayNumber = epochDays + localDays;
    if (!std::isfinite(dayNumber) || std::abs(dayNumber) >= maximumExactDayNumber) {
        return {};
    }
    const int minuteOfDay = static_cast<int>(localMinutes - localDays * minutesPerDay);

    // Shift by complete 400-year Gregorian cycles before using the bounded C++ calendar year.
    using namespace std::chrono;
    constexpr std::int64_t daysPerGregorianCycle = 146097;
    constexpr int yearsPerGregorianCycle = 400;
    const auto wholeDays = static_cast<std::int64_t>(dayNumber);
    auto cycles = wholeDays / daysPerGregorianCycle;
    if (wholeDays % daysPerGregorianCycle < 0) {
        --cycles;
    }
    constexpr sys_days epochDate = year{2000} / January / 1;
    const auto dayWithinCycle = static_cast<int>(wholeDays - cycles * daysPerGregorianCycle);
    const year_month_day date{epochDate + days{dayWithinCycle}};
    const auto calendarYear = static_cast<int>(date.year()) + cycles * yearsPerGregorianCycle;
    const auto monthIndex = static_cast<unsigned>(date.month()) - 1U;

    char zoneLabel[16] = "UTC";
    if (zoneHours != 0) {
        std::snprintf(zoneLabel, sizeof(zoneLabel), "UTC%+d", zoneHours);
    }
    char display[64]{};
    std::snprintf(
        display, sizeof(display), "%02u %s %lld · %02d:%02d %s",
        static_cast<unsigned>(date.day()), monthNames[monthIndex], static_cast<long long>(calendarYear),
        minuteOfDay / minutesPerHour, minuteOfDay % minutesPerHour, zoneLabel
    );
    return display;
}

} // namespace derivean::application::ui
