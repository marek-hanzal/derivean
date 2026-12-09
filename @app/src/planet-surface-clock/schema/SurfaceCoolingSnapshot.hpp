#pragma once

#include "planet-surface-clock/schema/SurfaceCoolingReadings.hpp"
#include "time/type/SimulationClock.hpp"

#include <optional>

namespace derivean::application {

struct SurfaceCoolingSnapshot {
    simulation::time::SimulationClock clock;
    std::optional<SurfaceCoolingReadings> cooling;
};

} // namespace derivean::application
