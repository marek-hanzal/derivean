#include "planet-calendar/fn/ReadLocalPlanetCalendarDate.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "planet-calendar/fn/ReadPlanetCalendarDate.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::chronology {

int computeUtcOffsetHoursFromLongitude(double longitudeDegrees) noexcept {
    if (!std::isfinite(longitudeDegrees)) {
        return 0;
    }
    const double wrappedLongitudeDegrees = std::remainder(longitudeDegrees, 360.0);
    const long roundedOffsetHours = std::lround(wrappedLongitudeDegrees / 15.0);
    return static_cast<int>(std::clamp(roundedOffsetHours, -12L, 12L));
}

std::optional<LocalPlanetCalendarReading> readLocalPlanetCalendarDate(const time::SimulationClock& confirmedClock,
                                                                      double longitudeDegrees) noexcept {
    const auto universalDate = readPlanetCalendarDate(confirmedClock);
    if (!universalDate.has_value()) {
        return std::nullopt;
    }

    const int utcOffsetHours = computeUtcOffsetHoursFromLongitude(longitudeDegrees);
    constexpr int secondsPerDay = static_cast<int>(secondsPerJulianDay);
    constexpr int secondsPerHour = 3600;
    int localSecondOfDay = universalDate->secondOfDay + utcOffsetHours * secondsPerHour;
    int dayAdjustment = 0;
    if (localSecondOfDay < 0) {
        localSecondOfDay += secondsPerDay;
        dayAdjustment = -1;
    } else if (localSecondOfDay >= secondsPerDay) {
        localSecondOfDay -= secondsPerDay;
        dayAdjustment = 1;
    }

    if (dayAdjustment == 0) {
        return LocalPlanetCalendarReading{
            .localDate =
                PlanetCalendarDate{
                    .year = universalDate->year,
                    .month = universalDate->month,
                    .dayOfMonth = universalDate->dayOfMonth,
                    .secondOfDay = localSecondOfDay,
                },
            .utcOffsetHours = utcOffsetHours,
        };
    }

    constexpr std::int64_t yearsPerGregorianCycle = 400;
    std::int64_t cycleIndex = universalDate->year / yearsPerGregorianCycle;
    std::int64_t yearInCycle = universalDate->year % yearsPerGregorianCycle;
    if (yearInCycle < 0) {
        yearInCycle += yearsPerGregorianCycle;
        --cycleIndex;
    }

    using namespace std::chrono;
    const year_month_day baseDate{
        year{static_cast<int>(yearInCycle)},
        month{universalDate->month},
        day{universalDate->dayOfMonth},
    };
    const year_month_day shiftedDate{sys_days{baseDate} + days{dayAdjustment}};
    const std::int64_t localYear = cycleIndex * yearsPerGregorianCycle + static_cast<int>(shiftedDate.year());

    return LocalPlanetCalendarReading{
        .localDate =
            PlanetCalendarDate{
                .year = localYear,
                .month = static_cast<unsigned>(shiftedDate.month()),
                .dayOfMonth = static_cast<unsigned>(shiftedDate.day()),
                .secondOfDay = localSecondOfDay,
            },
        .utcOffsetHours = utcOffsetHours,
    };
}

} // namespace derivean::simulation::chronology
