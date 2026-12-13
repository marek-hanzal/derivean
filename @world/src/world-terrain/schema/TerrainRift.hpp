#pragma once

#include "world-frame/schema/MaterialFrame.hpp"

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
};

} // namespace derivean::world
