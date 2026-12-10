#pragma once

#include "post-impact-planet/fn/EvaluatePostImpactPlanetCooling.hpp"
#include "time/type/SimulationClock.hpp"

#include <optional>

namespace derivean::application {

struct SurfaceCoolingSession {
    std::optional<simulation::postImpact::PostImpactPlanetSession> planet;
    std::optional<simulation::postImpact::PostImpactPlanetCooling> readings;
    std::optional<simulation::time::SimulationClock> latestRequestedClock;
    double latestSampledGeologicalAgeSeconds = 0.0;
};

} // namespace derivean::application
