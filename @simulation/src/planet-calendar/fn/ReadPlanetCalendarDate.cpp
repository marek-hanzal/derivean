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

    // Reduce the exact double-word elapsed offset modulo 86,400 s via FMA TwoProd before combining words so
    // odd seconds and midnight boundaries stay exact well past 2^53 s (~285 Myr after generation handoff).
    const auto age = time::normalizeSimulationClock(confirmed);
    const auto relativeEpoch = time::computeErrorFreeSum(age.epochSeconds, -planetGenerationEnd.epochSeconds);
    const auto lowSum = time::computeErrorFreeSum(relativeEpoch.localSeconds, age.localSeconds);
    const auto combinedHigh = time::computeErrorFreeSum(relativeEpoch.epochSeconds, lowSum.epochSeconds);
    const double elapsedHigh = combinedHigh.epochSeconds;

    const double coarseDays = std::floor(elapsedHigh / secondsPerJulianDay);
    const double coarseDaySecondsHigh = coarseDays * secondsPerJulianDay;
    const double coarseDaySecondsLow = std::fma(coarseDays, secondsPerJulianDay, -coarseDaySecondsHigh);
    const auto highRemainder = time::computeErrorFreeSum(elapsedHigh, -coarseDaySecondsHigh);
    const auto remainderSum =
        time::computeErrorFreeSum(highRemainder.epochSeconds, highRemainder.localSeconds - coarseDaySecondsLow);
    // Keep combinedHigh.localSeconds and lowSum.localSeconds separate through modulo-86,400 reduction so sub-second
    // residuals are never rounded away by a larger high-word carry even near 2^53 days (~2^69 s).
    const auto mediumRemainder = time::computeErrorFreeSum(remainderSum.epochSeconds, combinedHigh.localSeconds);
    const auto residualRemainder = time::computeErrorFreeSum(mediumRemainder.epochSeconds,
                                                             remainderSum.localSeconds + mediumRemainder.localSeconds);
    const auto fineRemainder = time::computeErrorFreeSum(residualRemainder.epochSeconds, lowSum.localSeconds);
    const auto normalizedRemainder = time::computeErrorFreeSum(
        fineRemainder.epochSeconds, residualRemainder.localSeconds + fineRemainder.localSeconds);
    // Floor the normalized double-word remainder (|low| <= 0.5*ulp(high) << 1 s) so tiny negative residuals just
    // before any whole second or midnight (e.g. +43200 - 2^-38 s) never round up to the next second or day.
    double flooredRemainderSeconds = std::floor(normalizedRemainder.epochSeconds);
    if (flooredRemainderSeconds == normalizedRemainder.epochSeconds && normalizedRemainder.localSeconds < 0.0) {
        flooredRemainderSeconds -= 1.0;
    }
    const double dayAdjustment = std::floor(flooredRemainderSeconds / secondsPerJulianDay);
    const double wholeDays = coarseDays + dayAdjustment;
    const double secondOfDay = flooredRemainderSeconds - dayAdjustment * secondsPerJulianDay;

    const double fullCycles = std::floor(wholeDays / static_cast<double>(daysPerGregorianCycle));
    constexpr double maximumExactDays = 9'007'199'254'740'992.0; // 2^53 days (~24.6 trillion years)
    constexpr auto maximumFullCycles = std::numeric_limits<std::int64_t>::max() / 400;
    if (!std::isfinite(wholeDays) || wholeDays < 0.0 || wholeDays >= maximumExactDays || !std::isfinite(fullCycles) ||
        fullCycles >= static_cast<double>(maximumFullCycles)) {
        return std::nullopt;
    }
    const auto dayInCycle = static_cast<days::rep>(wholeDays - fullCycles * static_cast<double>(daysPerGregorianCycle));
    const year_month_day date{origin + days{dayInCycle}};
    return PlanetCalendarDate{
        static_cast<std::int64_t>(fullCycles) * 400 + static_cast<int>(date.year()),
        static_cast<unsigned>(date.month()),
        static_cast<unsigned>(date.day()),
        static_cast<int>(secondOfDay),
    };
}

} // namespace derivean::simulation::chronology
