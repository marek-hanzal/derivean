#pragma once
#include "world-fracture/schema/FaultWall.hpp"

namespace derivean::world {

// A measurement between the facing rectangles. No assertion about material in the gap.
struct FaultGeometry {
    FaultWall first;
    FaultWall second;
    double overlapSquareMeters{};
    double openingCubicMeters{};
};

} // namespace derivean::world
