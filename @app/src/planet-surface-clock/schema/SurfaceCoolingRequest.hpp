#pragma once

#include "post-impact-cooling/fn/EvaluatePostImpactCooling.hpp"

namespace derivean::application {

struct SurfaceCoolingRequest {
    double seconds;
    simulation::postImpact::MantleConvection centerConvection;
};

} // namespace derivean::application
