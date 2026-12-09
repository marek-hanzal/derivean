#pragma once

#include "free-surface-channel/schema/FreeSurfaceChannelState.hpp"

namespace derivean::simulation::hydroelasticChannel {

struct HydroelasticChannelStep {
    freeSurfaceChannel::FreeSurfaceChannelState surface;
    // The following two fields are evaluated at the step midpoint.
    std::vector<double> lidPressureAnomaliesPascals;
    std::vector<double> drivingPressureAnomaliesPascals;
};

} // namespace derivean::simulation::hydroelasticChannel
