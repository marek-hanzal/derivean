#pragma once

#include "post-impact-planet/constant/PostImpactPlanetResolution.hpp"

#include <array>

namespace derivean::simulation::postImpact {

struct PostImpactPlanetCooling {
    std::array<double, postImpactPlanetRegionCount> surfaceTemperaturesKelvin;
    double storedEnergyLossJoules = 0.0;
    double radiatedEnergyJoules = 0.0;
    double absorbedEnergyJoules = 0.0;
    double transferredHeatFromWarmRegionsJoules = 0.0;
};

} // namespace derivean::simulation::postImpact
