#pragma once

#include "mixture-cooling/schema/MixtureEnthalpyTable.hpp"
#include "mixture-radial-cooling/schema/MixtureCoolingShell.hpp"

#include <vector>

namespace derivean::simulation::postImpact {

struct PostImpactCoolingSetup {
    mixtureCooling::MixtureEnthalpyTable enthalpyTable;
    std::vector<mixtureRadialCooling::MixtureCoolingShell> shells;
    double surfaceResistance;
    double firstStepSeconds;
    double stepGrowth;
};

} // namespace derivean::simulation::postImpact
