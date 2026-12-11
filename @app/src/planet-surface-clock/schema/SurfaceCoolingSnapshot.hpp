#pragma once

#include "secular-thermal/schema/SecularThermalPlanetState.hpp"
#include "time/schema/SimulationClock.hpp"

#include <cstdint>
#include <optional>

namespace derivean::application {

struct SurfaceCoolingSnapshot {
    simulation::time::SimulationClock clock;
    std::optional<simulation::secularThermal::SecularThermalPlanetState> secularThermal;
    double computeWallMilliseconds = 0.0;
    std::uint64_t worldRunIdentifier = 0U;
};

} // namespace derivean::application
