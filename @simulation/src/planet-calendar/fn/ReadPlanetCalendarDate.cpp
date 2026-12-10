#include "planet-calendar/fn/ReadPlanetCalendarDate.hpp"

#include "planet-chronology/fn/PlanPlanetAdvance.hpp"

#include <chrono>
#include <cmath>
#include <limits>

namespace derivean::simulation::chronology {

std::optional<PlanetCalendarDate> readPlanetCalendarDate(const time::SimulationClock& confirmed) noexcept {
    if (!isPlanetGenerationComplete(confirmed)) {
        return std::nullopt;
    }
    using namespace std::chrono;
    constexpr sys_days origin = year{0} / December / 21;
    constexpr auto daysPerGregorianCycle = (sys_days{year{400} / December / 21} - origin).count();

    // Keep both parts through floor so a rounded century-scale total cannot cross midnight early.
    const auto age = time::normalizeSimulationClock(confirmed);
    const auto relativeEpoch = time::computeErrorFreeSum(age.epochSeconds, -planetGenerationEnd.epochSeconds);
    const auto elapsed =
        time::computeErrorFreeSum(relativeEpoch.epochSeconds, relativeEpoch.localSeconds + age.localSeconds);
    const double integralPart = std::floor(elapsed.epochSeconds);
    const double wholeSeconds = integralPart + std::floor((elapsed.epochSeconds - integralPart) + elapsed.localSeconds);
    const double wholeDays = std::floor(wholeSeconds / secondsPerJulianDay);
    const double fullCycles = std::floor(wholeDays / static_cast<double>(daysPerGregorianCycle));
    constexpr auto maximumFullCycles = std::numeric_limits<std::int64_t>::max() / 400;
    if (fullCycles >= static_cast<double>(maximumFullCycles) || !std::isfinite(fullCycles)) {
        return std::nullopt;
    }
    const auto dayInCycle = static_cast<days::rep>(std::fmod(wholeDays, static_cast<double>(daysPerGregorianCycle)));
    const year_month_day date{origin + days{dayInCycle}};
    return PlanetCalendarDate{
        static_cast<std::int64_t>(fullCycles) * 400 + static_cast<int>(date.year()),
        static_cast<unsigned>(date.month()),
        static_cast<unsigned>(date.day()),
        static_cast<int>(std::fmod(wholeSeconds, secondsPerJulianDay)),
    };
}

} // namespace derivean::simulation::chronology
