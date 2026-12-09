#include "geological-calendar/fn/ComputeGeologicalCalendarDate.hpp"

#include "astronomy/fn/DoubleDoubleAstronomyMath.hpp"
#include "astronomy/solar/constant/OrbitalRevolutionRadians.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>

namespace derivean::simulation::chronology {

GeologicalCalendarDate computeGeologicalCalendarDate(
    const time::SimulationClock& ageSinceImpact, double wrappedSolarLongitudeRadians
) noexcept {
    using namespace astronomy;
    using namespace std::chrono;
    const auto clock = time::clampNonNegativeSimulationClock(ageSinceImpact);
    const auto ageSeconds = makeDoubleDoubleFromSum(clock.epochSeconds, clock.localSeconds);
    const auto ageYears = divideDoubleDouble(ageSeconds, makeDoubleDouble(secondsPerJulianYear));
    const double completedYears = std::floor(ageYears.highPart);
    const auto yearSinceImpact = static_cast<std::int64_t>(completedYears) -
        (completedYears == ageYears.highPart && ageYears.lowPart < 0.0);

    // Adopt familiar Northern Hemisphere equinox and solstice dates as calendar anchors.
    // Common reference years keep the mapping continuous when the geological age increments.
    constexpr year referenceYear{2001};
    constexpr std::array seasonStarts{
        sys_days{referenceYear / March / 20}, sys_days{referenceYear / June / 21},
        sys_days{referenceYear / September / 22}, sys_days{referenceYear / December / 21},
        sys_days{(referenceYear + years{1}) / March / 20},
    };
    constexpr int seasonsPerYear = 4;
    constexpr double radiansPerSeason = orbitalRevolutionRadians / seasonsPerYear;
    const double seasonalPosition = wrappedSolarLongitudeRadians / radiansPerSeason;
    const int signedSeason = static_cast<int>(std::floor(seasonalPosition));
    const int season = (signedSeason + seasonsPerYear) % seasonsPerYear;
    const auto seasonDays = static_cast<int>((seasonStarts[season + 1] - seasonStarts[season]).count());
    const auto dateOffset = static_cast<int>(std::floor((seasonalPosition - signedSeason) * seasonDays));
    const year_month_day date{seasonStarts[season] + days{std::min(dateOffset, seasonDays - 1)}};
    return {yearSinceImpact, static_cast<unsigned>(date.month()), static_cast<unsigned>(date.day())};
}

} // namespace derivean::simulation::chronology
