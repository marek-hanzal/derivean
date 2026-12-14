#pragma once
#include <cstdint>

namespace derivean::world {
struct VolumeContribution {
    std::uint32_t point;
    double occupiedCubicMeters;
    // A geometric volume fraction. A varying conserved field need not have this inventory fraction.
    double fractionOfPoint;
};
} // namespace derivean::world
