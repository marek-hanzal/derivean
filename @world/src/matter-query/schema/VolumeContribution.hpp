#pragma once
#include <cstdint>

namespace derivean::world {
struct VolumeContribution {
    std::uint32_t point;
    double occupiedCubicMeters;
    double fractionOfPoint;
};
} // namespace derivean::world
