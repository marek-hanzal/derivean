#include "solar-calendar/fn/ComputeMeanSolarCalendar.hpp"

#include <cmath>

namespace derivean::simulation::astronomy {

MeanSolarCalendarReading computeMeanSolarCalendar(const DoubleDoubleValue& elapsedMeanSolarDays,
                                                  double longitudeDegrees) noexcept {
    constexpr int secondsPerDisplayDay = 86400;
    const double wholeElapsedDays = std::floor(elapsedMeanSolarDays.highPart);
    // Keep the low word when several trillion days have passed. Apply the longitude
    // and noon offset to the fractional day, leaving the integral day count exact.
    const double fractionalDay = (elapsedMeanSolarDays.highPart - wholeElapsedDays) + elapsedMeanSolarDays.lowPart;
    const double localSeconds = std::floor((fractionalDay + 0.5 + longitudeDegrees / 360.0) * secondsPerDisplayDay);
    const double localDayCarry = std::floor(localSeconds / secondsPerDisplayDay);
    return {
        static_cast<std::int64_t>(wholeElapsedDays + localDayCarry) + 1,
        static_cast<int>(localSeconds - localDayCarry * secondsPerDisplayDay),
    };
}

} // namespace derivean::simulation::astronomy
