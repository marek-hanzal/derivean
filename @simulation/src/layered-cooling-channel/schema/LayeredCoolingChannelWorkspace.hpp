#pragma once

#include "free-surface-channel/schema/FreeSurfaceChannelState.hpp"
#include "free-surface-channel/schema/FreeSurfaceChannelWorkspace.hpp"

#include <vector>

namespace derivean::simulation::layeredCoolingChannel {

struct LayeredCoolingChannelWorkspace {
    freeSurfaceChannel::FreeSurfaceChannelState surface;
    freeSurfaceChannel::FreeSurfaceChannelState advancedSurface;
    freeSurfaceChannel::FreeSurfaceChannelWorkspace surfaceWorkspace;
    std::vector<double> previousTemperatures;
    std::vector<double> previousLiquidMasses;
    std::vector<double> cooledLiquidMasses;
    std::vector<double> previousColumnMasses;
    std::vector<double> shares;
    std::vector<double> outgoingFromLeftFace;
};

} // namespace derivean::simulation::layeredCoolingChannel
