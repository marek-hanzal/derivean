#pragma once

#include "planet-calendar/schema/LocalPlanetCalendarReading.hpp"
#include "time/schema/SimulationClock.hpp"

#include <optional>

namespace derivean::simulation::chronology {

// Standard 15-degree solar/civil timezone offset clamped to [-12, +12] from east-positive longitude in degrees.
[[nodiscard]] int computeUtcOffsetHoursFromLongitude(double longitudeDegrees) noexcept;

// Local proleptic Gregorian calendar date and timezone offset at east-positive longitude.
// Returns std::nullopt strictly whenever confirmedClock precedes planetGenerationEnd (4.568 Gyr).
[[nodiscard]] std::optional<LocalPlanetCalendarReading> readLocalPlanetCalendarDate(
    const time::SimulationClock& confirmedClock, double longitudeDegrees) noexcept;

} // namespace derivean::simulation::chronology
