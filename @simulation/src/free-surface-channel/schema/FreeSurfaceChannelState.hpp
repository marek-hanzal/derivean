#pragma once

#include <vector>

namespace derivean::simulation::freeSurfaceChannel {

struct FreeSurfaceChannelState {
    // Depth minus reference depth. Storing the difference retains precision near equilibrium.
    std::vector<double> cellSurfaceOffsetsMeters;
    // Interior face velocity for full depth. A depth weight scales this coordinate by the
    // square root of the mobile depth fraction. End walls have zero normal flow.
    std::vector<double> faceVelocitiesMetersPerSecond;
};

} // namespace derivean::simulation::freeSurfaceChannel
