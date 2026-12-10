#pragma once

#include "post-impact-melt-cooling/schema/PostImpactMeltCoolingPlan.hpp"
#include "post-impact-planet-initial-state/constant/PostImpactThermalSeed.hpp"
#include "time/type/SimulationClock.hpp"

#include <optional>

namespace derivean::application {

struct SurfaceCoolingRequest {
    simulation::time::SimulationClock clock;
    std::uint64_t impactSeed = simulation::postImpact::referenceImpactThermalSeed;
    std::optional<simulation::postImpact::PostImpactMeltCoolingPlan> meltCoolingPlan;
};

} // namespace derivean::application
