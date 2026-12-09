#pragma once

#include "mixture-radial-cooling/schema/CompactMixtureCoolingShell.hpp"

#include <vector>

namespace derivean::simulation::postImpact {

struct PostImpactPatchColumn {
    std::vector<mixtureRadialCooling::CompactMixtureCoolingShell> shells;
    double surfaceTemperatureKelvin;
    double radiatedJoulesPerSquareMeter = 0.0;
};

} // namespace derivean::simulation::postImpact
