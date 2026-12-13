#pragma once

#include "world-frame/schema/MaterialFrame.hpp"
#include "world-lava/schema/LavaChannel.hpp"

#include <cstdint>

namespace derivean::world {

// Frame axes are transverse, along strike and outward. Heights are
// equivalent metres of stock per reference area relative to the local bed.
struct TerrainRift {
    std::uint32_t markerIndex{};
    MaterialFrame frame{};
    double halfLengthMeters{};
    double halfMouthMeters{};
    double halfBaseMeters{};
    double overlapMeters{};
    double halfStepMeters{};
    double flankWidthMeters{};
    // Length of the narrowing portion at each end. A rectangular
    // fracture has zero tip length, a pointed one has a positive length.
    double tipLengthMeters{};
    LavaChannel lava{};
};

} // namespace derivean::world
