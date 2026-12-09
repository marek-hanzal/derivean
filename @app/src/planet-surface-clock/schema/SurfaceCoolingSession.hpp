#pragma once

#include "post-impact-planet/fn/EvaluatePostImpactPlanetCooling.hpp"
#include "post-impact-surface-patch/fn/EvaluatePostImpactPatch.hpp"

namespace derivean::application {

struct SurfaceCoolingSession {
    std::optional<simulation::postImpact::PostImpactPatchSession> uniform;
    std::optional<simulation::postImpact::PostImpactPatchSession> centerConduction;
    std::optional<simulation::postImpact::PostImpactPlanetSession> planet;
    std::optional<simulation::postImpact::PostImpactPlanetCooling> planetReadings;
    double planetReadingAgeSeconds = 0.0;
    double latestRequestedSeconds = 0.0;
};

} // namespace derivean::application
