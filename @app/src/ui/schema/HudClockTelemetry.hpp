#pragma once

#include "time/type/SimulationClock.hpp"

namespace derivean::application::ui {

struct HudClockTelemetry {
    bool isSimulationPaused = false;
    simulation::time::SimulationClock worldElapsedSimulationClock{};
};

} // namespace derivean::application::ui
