#pragma once

#include "post-impact-planet/fn/EvaluatePostImpactPlanetCooling.hpp"

namespace derivean::application {

struct SurfaceCoolingSession {
    std::optional<simulation::postImpact::PostImpactPlanetSession> planet;
    std::optional<simulation::postImpact::PostImpactPlanetCooling> readings;
    double latestRequestedSeconds = 0.0;
};

} // namespace derivean::application
