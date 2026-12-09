#pragma once

#include "post-impact-planet/schema/PostImpactPlanetCooling.hpp"

#include <optional>

namespace derivean::simulation::postImpact {

[[nodiscard]] std::optional<PostImpactPlanetCooling> evaluatePostImpactPlanetCooling(
    double elapsedSeconds, bool includeSunlight = true);

} // namespace derivean::simulation::postImpact
