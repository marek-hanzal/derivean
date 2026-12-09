#pragma once

#include "post-impact-planet/constant/PostImpactPlanetResolution.hpp"
#include "post-impact-planet/schema/RegionalCoolingColumn.hpp"

#include <array>

namespace derivean::simulation::postImpact {

struct RegionalCoolingFrame {
    std::array<RegionalCoolingColumn, postImpactPlanetRegionCount> columns;
    double radiatedEnergyJoules = 0.0;
    double transferredHeatFromWarmRegionsJoules = 0.0;
};

} // namespace derivean::simulation::postImpact
