#pragma once

#include "conductive-layer-column/schema/ConductiveLayer.hpp"

#include <vector>

namespace derivean::simulation::layeredCoolingChannel {

struct LayeredCoolingChannelState {
    std::vector<std::vector<conductiveLayerColumn::ConductiveLayer>> columns;
    std::vector<double> faceWeightedVelocitiesMetersPerSecond;
    std::vector<double> faceDepthWeights;
    double radiatedJoules = 0.0;
};

} // namespace derivean::simulation::layeredCoolingChannel
