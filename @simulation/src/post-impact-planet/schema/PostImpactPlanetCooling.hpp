#pragma once

#include "post-impact-planet/constant/PostImpactPlanetResolution.hpp"
#include "post-impact-relief/schema/PostImpactSurfaceContraction.hpp"

#include <array>

namespace derivean::simulation::postImpact {

struct PostImpactPlanetCooling {
    std::array<double, postImpactPlanetRegionCount> surfaceTemperaturesKelvin;
    std::array<PostImpactSurfaceContraction, postImpactPlanetRegionCount> surfaceContraction{};
    double storedEnergyLossJoules = 0.0;
    double radiatedEnergyJoules = 0.0;
    double absorbedEnergyJoules = 0.0;
    double transferredHeatFromWarmRegionsJoules = 0.0;
    double solidLidVolumeChangeCubicMeters = 0.0;
};

} // namespace derivean::simulation::postImpact
