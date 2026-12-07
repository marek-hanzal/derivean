#pragma once

#include "time/type/SimulationClock.hpp"

#include <string>

namespace derivean::application::ui {

std::string formatLocalGameClock(
    const simulation::time::SimulationClock& worldClock,
    double solarDaySeconds,
    double longitudeDegrees
);

} // namespace derivean::application::ui
