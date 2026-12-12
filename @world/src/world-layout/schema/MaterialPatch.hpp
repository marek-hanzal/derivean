#pragma once

#include "world-layout/schema/MaterialFill.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include "world-volume/schema/VolumeBounds.hpp"

namespace derivean::world {

struct MaterialPatch {
    Vector3Double centerInFrameMeters;
    double edgeMeters{};
    MaterialFill fill;
    VolumeBounds boundsMeters{};
    double occupiedCubicMeters{}; // Clipped support computed at assembly.
};

} // namespace derivean::world
