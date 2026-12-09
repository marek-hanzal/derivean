#pragma once

#include <vector>

namespace derivean::simulation::freeSurfaceChannel {

struct FreeSurfaceChannelState {
    // Depth minus reference depth. Storing the difference retains precision near equilibrium.
    std::vector<double> cellSurfaceOffsetsMeters;
    // One velocity per interior face. An end wall has zero normal flow by construction.
    std::vector<double> faceVelocitiesMetersPerSecond;
};

} // namespace derivean::simulation::freeSurfaceChannel
