#pragma once

#include "mixture-radial-cooling/schema/MixtureCoolingBoundary.hpp"
#include "mixture-radial-cooling/schema/MixtureCoolingShell.hpp"
#include "post-impact-lid-bond/schema/LidBondReading.hpp"

#include <vector>

namespace derivean::simulation::postImpact {

struct PostImpactRadialFrame {
    std::vector<mixtureRadialCooling::MixtureCoolingShell> shells;
    mixtureRadialCooling::MixtureCoolingBoundary boundary;
    LidBondReading bond{};
    bool allowSplitConvection = false;
};

} // namespace derivean::simulation::postImpact
