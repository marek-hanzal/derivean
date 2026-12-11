#pragma once

#include "planet-calendar/schema/PlanetCalendarDate.hpp"
#include "time/schema/SimulationClock.hpp"

#include <optional>

namespace derivean::simulation::chronology {

[[nodiscard]] std::optional<PlanetCalendarDate> readPlanetCalendarDate(const time::SimulationClock& confirmed) noexcept;

} // namespace derivean::simulation::chronology
