#pragma once

#include "post-impact-planet/schema/PostImpactPlanetCooling.hpp"
#include "post-impact-planet-initial-state/constant/PostImpactThermalSeed.hpp"

#include <optional>

namespace derivean::simulation::postImpact {

[[nodiscard]] std::optional<PostImpactPlanetCooling> evaluatePostImpactPlanetCooling(
    double elapsedSeconds, bool includeSunlight = true, std::optional<std::uint64_t> impactSeed = referenceImpactThermalSeed);

} // namespace derivean::simulation::postImpact
