#pragma once

#include "material-slice/schema/MaterialReading.hpp"

namespace derivean::engine {

struct VolumeReading {
    double volumeCubicMeters{};
    MaterialReading material{};
};

} // namespace derivean::engine
