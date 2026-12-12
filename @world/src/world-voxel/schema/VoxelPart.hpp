#pragma once

#include "world-volume/schema/VolumeAddress.hpp"

namespace derivean::world {

struct VoxelPart {
    VolumeAddress address;
    double volumeCubicMeters{};
};

} // namespace derivean::world
