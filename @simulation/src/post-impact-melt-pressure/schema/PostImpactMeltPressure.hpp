#pragma once

#include "post-impact-melt-pressure/schema/PostImpactMeltPressureLayer.hpp"

#include <vector>

namespace derivean::simulation::postImpact {

struct PostImpactMeltPressure {
    std::vector<PostImpactMeltPressureLayer> layers;
    double pressureForceTowardSecondNewtons = 0.0;
    double areaWeightedPressureDifferencePascals = 0.0;
};

} // namespace derivean::simulation::postImpact
