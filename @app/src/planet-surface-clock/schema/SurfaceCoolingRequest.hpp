#pragma once

#include "post-impact-melt-cooling/schema/PostImpactMeltCoolingPlan.hpp"
#include "post-impact-planet-initial-state/constant/PostImpactThermalSeed.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "time/type/SimulationClock.hpp"

#include <cstdint>
#include <optional>

namespace derivean::application {

struct SurfaceCoolingRequest {
    simulation::time::SimulationClock clock;
    std::uint64_t impactSeed = simulation::postImpact::referenceImpactThermalSeed;
    std::optional<simulation::postImpact::PostImpactMeltCoolingPlan> meltCoolingPlan = std::nullopt;
    bool evaluateSecularThermal = false;
    std::uint32_t secularSubdivisionLevel = simulation::sphere::standardPlanetarySubdivisionLevel;
    std::uint64_t worldRunIdentifier = 1U;
};

} // namespace derivean::application
