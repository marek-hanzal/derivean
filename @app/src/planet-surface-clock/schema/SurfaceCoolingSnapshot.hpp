#pragma once

#include "post-impact-planet/schema/PostImpactPlanetCooling.hpp"
#include "secular-thermal/schema/SecularThermalPlanetState.hpp"
#include "time/type/SimulationClock.hpp"

#include <cstdint>
#include <optional>

namespace derivean::application {

struct SurfaceCoolingSnapshot {
    simulation::time::SimulationClock clock;
    std::optional<simulation::postImpact::PostImpactPlanetCooling> cooling;
    double computeWallMilliseconds = 0.0;
    std::optional<simulation::secularThermal::SecularThermalPlanetState> secularThermal;
    std::uint64_t worldRunIdentifier = 0U;
};

} // namespace derivean::application
