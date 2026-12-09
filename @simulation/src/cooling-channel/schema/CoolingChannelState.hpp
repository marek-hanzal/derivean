#pragma once

#include "free-surface-channel/schema/FreeSurfaceChannelState.hpp"

namespace derivean::simulation::coolingChannel {

struct CoolingChannelState {
    freeSurfaceChannel::FreeSurfaceChannelState channel;
    std::vector<double> cellEnthalpiesJoules; // Full columns, relative to their solidus.
    std::vector<double> faceDepthWeights; // Square roots of mobile depth fractions.
    double radiatedJoules = 0.0;
};

} // namespace derivean::simulation::coolingChannel
