#pragma once

#include "post-impact-planet/constant/PostImpactPlanetResolution.hpp"
#include "post-impact-lid-deformation/schema/PostImpactLidDeformation.hpp"
#include "post-impact-planet/schema/RegionalCoolingColumn.hpp"

#include <array>
#include <optional>

namespace derivean::simulation::postImpact {

struct RegionalCoolingFrame {
    std::array<RegionalCoolingColumn, postImpactPlanetRegionCount> columns;
    double radiatedEnergyJoules = 0.0;
    double transferredHeatFromWarmRegionsJoules = 0.0;
    std::optional<PostImpactLidDeformation> lidDeformation;
    bool allowSplitConvection = false;
};

} // namespace derivean::simulation::postImpact
