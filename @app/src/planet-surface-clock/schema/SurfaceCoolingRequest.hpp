#pragma once

#include "post-impact-cooling/fn/EvaluatePostImpactCooling.hpp"
#include "post-impact-planet-initial-state/constant/PostImpactThermalSeed.hpp"
#include "time/type/SimulationClock.hpp"

namespace derivean::application {

struct SurfaceCoolingRequest {
    simulation::time::SimulationClock clock;
    simulation::postImpact::MantleConvection centerConvection;
    bool includePlanetCooling = false;
    std::uint64_t impactSeed = simulation::postImpact::referenceImpactThermalSeed;
};

} // namespace derivean::application
