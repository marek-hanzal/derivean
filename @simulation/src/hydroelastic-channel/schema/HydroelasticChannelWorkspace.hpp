#pragma once

#include <vector>

namespace derivean::simulation::hydroelasticChannel {

struct HydroelasticChannelWorkspace {
    std::vector<double> heightRates;
    std::vector<double> pressure;
    std::vector<double> midpointVelocities;
};

} // namespace derivean::simulation::hydroelasticChannel
