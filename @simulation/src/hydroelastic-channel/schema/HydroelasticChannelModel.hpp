#pragma once

#include "free-surface-channel/schema/FreeSurfaceChannelGeometry.hpp"

#include <vector>

namespace derivean::simulation::hydroelasticChannel {

struct HydroelasticChannelModel {
    freeSurfaceChannel::FreeSurfaceChannelGeometry liquidGeometry;
    double stepSeconds;
    std::vector<double> lidMassKilogramsPerSquareMeter;
    std::vector<double> bendingStiffnessPascalsPerMeter;
    std::vector<double> midpointFactor;
};

} // namespace derivean::simulation::hydroelasticChannel
