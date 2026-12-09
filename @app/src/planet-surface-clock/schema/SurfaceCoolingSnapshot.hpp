#pragma once

#include "post-impact-cooling/schema/PostImpactCoolingState.hpp"

#include <optional>

namespace derivean::application {

struct SurfaceCoolingSnapshot {
    double seconds;
    std::optional<simulation::postImpact::PostImpactCoolingState> cooling;
};

} // namespace derivean::application
