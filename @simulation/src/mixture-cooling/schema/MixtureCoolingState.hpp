#pragma once

#include "mixture-cooling/schema/MixtureConstituentReading.hpp"

#include <vector>

namespace derivean::simulation::mixtureCooling {

struct MixtureCoolingState {
    double temperatureKelvin;
    double sensibleHeatRemovedJoules;
    double latentHeatReleasedJoules;
    double heatRemovedJoules;
    double remainingEnthalpyJoules;
    double initialEnthalpyJoules;
    std::vector<MixtureConstituentReading> constituents;
};

} // namespace derivean::simulation::mixtureCooling
