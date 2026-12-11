#include "solar-calendar/fn/ComputeMeanSolarCalendar.hpp"

#include "astronomy/fn/DoubleDoubleAstronomyMath.hpp"

#include <cmath>

namespace derivean::simulation::astronomy {

namespace {

[[nodiscard]] double floorNormalizedDoubleDouble(const DoubleDoubleValue& value) noexcept {
    const double flooredHigh = std::floor(value.highPart);
    return (flooredHigh == value.highPart && value.lowPart < 0.0) ? (flooredHigh - 1.0) : flooredHigh;
}

} // namespace

MeanSolarCalendarReading computeMeanSolarCalendar(const DoubleDoubleValue& elapsedMeanSolarDays,
                                                  double longitudeDegrees) noexcept {
    if (!std::isfinite(elapsedMeanSolarDays.highPart) || !std::isfinite(elapsedMeanSolarDays.lowPart) ||
        !std::isfinite(longitudeDegrees)) {
        return {};
    }
    constexpr double secondsPerDisplayDay = 86400.0;
    constexpr double secondsPerDegreeLongitude = 240.0;
    constexpr double maximumExactDays = 9'007'199'254'740'992.0; // 2^53 days (~24.6 trillion years)
    if (std::abs(longitudeDegrees) >= 360.0 * maximumExactDays) {
        return {};
    }
    const DoubleDoubleValue normalizedDays =
        makeDoubleDoubleFromSum(elapsedMeanSolarDays.highPart, elapsedMeanSolarDays.lowPart);
    if (!std::isfinite(normalizedDays.highPart) || !std::isfinite(normalizedDays.lowPart)) {
        return {};
    }
    const double wholeElapsedDays = std::floor(normalizedDays.highPart);
    const DoubleDoubleValue fractionalElapsed =
        makeDoubleDoubleFromSum(normalizedDays.highPart - wholeElapsedDays, normalizedDays.lowPart);
    // Apply longitude directly in exact seconds (longitudeDegrees * 240 s/deg) after stripping whole 360-degree turns
    // via FMA so non-dyadic longitude/360 fractions (e.g. 3 deg -> 720 s) never pick up negative floor residuals.
    const double longitudeWholeDays = std::floor(longitudeDegrees / 360.0);
    const double longitudeResidualDegrees = std::fma(-longitudeWholeDays, 360.0, longitudeDegrees);
    const DoubleDoubleValue shiftedDays = addDoubleDouble(fractionalElapsed, makeDoubleDouble(0.5));
    const DoubleDoubleValue localSeconds =
        addDoubleDouble(multiplyDoubleDouble(shiftedDays, makeDoubleDouble(secondsPerDisplayDay)),
                        makeDoubleDoubleFromProduct(longitudeResidualDegrees, secondsPerDegreeLongitude));
    const double flooredSeconds = floorNormalizedDoubleDouble(localSeconds);
    const double dayAdjustment = std::floor(flooredSeconds / secondsPerDisplayDay);
    const double totalWholeDays = wholeElapsedDays + longitudeWholeDays + dayAdjustment;
    const double secondOfDayDouble = flooredSeconds - dayAdjustment * secondsPerDisplayDay;
    if (!std::isfinite(totalWholeDays) || std::abs(totalWholeDays) >= maximumExactDays ||
        !std::isfinite(secondOfDayDouble) || secondOfDayDouble < 0.0 || secondOfDayDouble >= secondsPerDisplayDay) {
        return {};
    }
    return {
        static_cast<std::int64_t>(totalWholeDays) + 1,
        static_cast<int>(secondOfDayDouble),
    };
}

} // namespace derivean::simulation::astronomy
