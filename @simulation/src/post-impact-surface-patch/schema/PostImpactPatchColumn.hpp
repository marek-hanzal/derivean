#pragma once

#include "mixture-radial-cooling/schema/MixtureCoolingShell.hpp"

#include <vector>

namespace derivean::simulation::postImpact {

struct PostImpactPatchColumn {
    std::vector<mixtureRadialCooling::MixtureCoolingShell> shells;
    std::vector<mixtureRadialCooling::MixtureCoolingShell> trial;
    double surfaceTemperatureKelvin;
    double radiatedJoulesPerSquareMeter = 0.0;
};

} // namespace derivean::simulation::postImpact
