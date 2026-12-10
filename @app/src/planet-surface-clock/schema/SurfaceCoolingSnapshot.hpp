#pragma once

#include "post-impact-planet/schema/PostImpactPlanetCooling.hpp"
#include "time/type/SimulationClock.hpp"

#include <optional>

namespace derivean::application {

struct SurfaceCoolingSnapshot {
    simulation::time::SimulationClock clock;
    std::optional<simulation::postImpact::PostImpactPlanetCooling> cooling;
    double computeWallMilliseconds = 0.0;
};

} // namespace derivean::application
