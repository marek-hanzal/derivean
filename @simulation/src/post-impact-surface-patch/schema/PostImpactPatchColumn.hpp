#pragma once

#include "mixture-radial-cooling/schema/MixtureCoolingShell.hpp"

#include <vector>

namespace derivean::simulation::postImpact {

struct PostImpactPatchColumn {
    std::vector<mixtureRadialCooling::MixtureCoolingShell> shells;
    double surfaceTemperatureKelvin;
    double radiatedJoulesPerSquareMeter = 0.0;
};

} // namespace derivean::simulation::postImpact
