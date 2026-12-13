#pragma once

#include "material-slice/schema/MaterialReading.hpp"

#include <cstdint>

namespace derivean::engine {

struct VolumeReading {
    double volumeCubicMeters{};
    MaterialReading material{};
    std::uint32_t ownerRadialIndex{}; // Spherical material interval, independent of the sampled grid volume.
};

} // namespace derivean::engine
