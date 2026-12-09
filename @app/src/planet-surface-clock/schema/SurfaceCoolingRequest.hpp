#pragma once

#include "post-impact-cooling/fn/EvaluatePostImpactCooling.hpp"
#include "post-impact-planet-initial-state/constant/PostImpactThermalSeed.hpp"

namespace derivean::application {

struct SurfaceCoolingRequest {
    double seconds;
    simulation::postImpact::MantleConvection centerConvection;
    bool includePlanetCooling = false;
    std::uint64_t impactSeed = simulation::postImpact::referenceImpactThermalSeed;
};

} // namespace derivean::application
