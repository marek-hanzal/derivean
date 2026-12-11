#pragma once

#include "time/schema/SimulationClock.hpp"

namespace derivean::application::ui {

struct HudClockTelemetry {
    bool isSimulationPaused = false;
    simulation::time::SimulationClock worldElapsedSimulationClock{};
};

} // namespace derivean::application::ui
