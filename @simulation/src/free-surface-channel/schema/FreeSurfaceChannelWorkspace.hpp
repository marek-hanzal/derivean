#pragma once

#include <vector>

namespace derivean::simulation::freeSurfaceChannel {

struct FreeSurfaceChannelWorkspace {
    std::vector<double> upperFactors;
    std::vector<double> midpointVelocities;
};

} // namespace derivean::simulation::freeSurfaceChannel
