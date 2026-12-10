#pragma once

#include "post-impact-planet-initial-state/schema/PostImpactPlanetOrigin.hpp"
#include "post-impact-planet/schema/RegionalCoolingFrame.hpp"

namespace derivean::simulation::postImpact {

struct PostImpactPlanetInitialState {
    RegionalCoolingFrame frame;
    std::array<std::vector<double>, postImpactPlanetRegionCount> initialEnthalpy;
    std::array<double, postImpactPlanetRegionCount> initialLidVolumeChangeCubicMetersPerSquareMeter{};
    PostImpactPlanetOrigin origin;
};

} // namespace derivean::simulation::postImpact
