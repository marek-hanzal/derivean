#pragma once

#include "mixture-radial-cooling/schema/CompactMixtureCoolingShell.hpp"

#include <vector>

namespace derivean::simulation::postImpact {

struct RegionalCoolingColumn {
    std::vector<mixtureRadialCooling::CompactMixtureCoolingShell> shells;
    double surfaceTemperatureKelvin;
};

} // namespace derivean::simulation::postImpact
