#pragma once

#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"

namespace derivean::engine::surfaceExplorer {

struct SurfaceMotion {
    double forward = 0.0;
    double lateral = 0.0;
    bool accelerated = false;
    bool jump = false;
    double vertical = 0.0;
    double cruiseMetersPerSecond = flightMetersPerSecond;
};

} // namespace derivean::engine::surfaceExplorer
