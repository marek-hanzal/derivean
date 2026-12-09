#pragma once

#include "free-surface-channel/schema/FreeSurfaceChannelBalance.hpp"

namespace derivean::simulation::hydroelasticChannel {

struct HydroelasticChannelBalance {
    freeSurfaceChannel::FreeSurfaceChannelBalance liquid;
    double bendingEnergyJoules = 0.0;
    double lidKineticEnergyJoules = 0.0;
};

} // namespace derivean::simulation::hydroelasticChannel
