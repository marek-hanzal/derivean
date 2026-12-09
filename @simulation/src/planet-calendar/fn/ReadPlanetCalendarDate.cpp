#include "planet-calendar/fn/ReadPlanetCalendarDate.hpp"

#include "planet-chronology/fn/PlanPlanetAdvance.hpp"

#include <chrono>
#include <cmath>
#include <limits>

namespace derivean::simulation::chronology {

std::optional<PlanetCalendarDate> readPlanetCalendarDate(const time::SimulationClock& confirmed) noexcept {
    if (!isPlanetGenerationComplete(confirmed)) return std::nullopt;
    using namespace std::chrono;
    constexpr sys_days origin = year{0} / December / 21;
    constexpr auto daysPerGregorianCycle = (sys_days{year{400} / December / 21} - origin).count();

    // Remove the geological epoch first, then split the civil timestamp into Gregorian cycles.
    const double elapsedSeconds = time::computeSimulationClockDifferenceSeconds(confirmed, planetGenerationEnd);
    const double wholeSeconds = std::floor(elapsedSeconds);
    const double wholeDays = std::floor(wholeSeconds / secondsPerJulianDay);
    const double fullCycles = std::floor(wholeDays / static_cast<double>(daysPerGregorianCycle));
    if (fullCycles >= static_cast<double>(std::numeric_limits<std::int64_t>::max() / 400) || !std::isfinite(fullCycles)) return std::nullopt;
    const auto dayInCycle = static_cast<days::rep>(std::fmod(wholeDays, static_cast<double>(daysPerGregorianCycle)));
    const year_month_day date{origin + days{dayInCycle}};
    return PlanetCalendarDate{
        static_cast<std::int64_t>(fullCycles) * 400 + static_cast<int>(date.year()),
        static_cast<unsigned>(date.month()), static_cast<unsigned>(date.day()),
        static_cast<int>(std::fmod(wholeSeconds, secondsPerJulianDay)),
    };
}

} // namespace derivean::simulation::chronology
