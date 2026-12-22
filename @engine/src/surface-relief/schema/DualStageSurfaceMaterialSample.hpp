#pragma once

#include "surface-relief/schema/SurfaceMaterialSample.hpp"

namespace derivean::engine::surfaceExplorer {

struct DualStageSurfaceMaterialSample {
    SurfaceMaterialSample primary{};
    SurfaceMaterialSample secondary{};
    double primaryElevationMeters = 0.0;
    double secondaryElevationMeters = 0.0;
    bool hasDistinctSecondary = false;
};

} // namespace derivean::engine::surfaceExplorer
