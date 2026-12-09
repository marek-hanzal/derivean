#pragma once

#include "mixture-radial-cooling/schema/MixtureCoolingShell.hpp"
#include "post-impact-covered-melt/schema/PostImpactCoveredMeltFlow.hpp"

#include <array>
#include <vector>

namespace derivean::simulation::postImpact {

struct PostImpactMeltCoolingEvent {
    PostImpactCoveredMeltFlow flow;
    std::size_t shellIndex;
    std::array<std::vector<mixtureRadialCooling::MixtureCoolingShell>, 2> loadedShells;
    double netMassTowardSecondKilograms = 0.0;
    double netEnthalpyTowardSecondJoules = 0.0;
    unsigned checkpoints = 0;
};

} // namespace derivean::simulation::postImpact
