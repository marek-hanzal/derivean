#pragma once

#include "mixture-radial-cooling/schema/MixtureCoolingShell.hpp"

#include <vector>

namespace derivean::simulation::postImpact {

struct PostImpactPlanetColumn {
    std::vector<mixtureRadialCooling::MixtureCoolingShell> shells;
    double surfaceTemperatureKelvin;
};

} // namespace derivean::simulation::postImpact
