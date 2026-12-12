#pragma once

#include "world-volume/schema/VolumeAddress.hpp"

namespace derivean::world {

struct VolumeSample {
    VolumeAddress address;
    double volumeCubicMeters{};
    double innerRadiusOnRayMeters{};
    double outerRadiusOnRayMeters{};
};

} // namespace derivean::world
