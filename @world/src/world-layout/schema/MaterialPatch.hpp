#pragma once

#include "world-cut/schema/CarriedCut.hpp"
#include "world-layout/schema/MaterialFill.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include "world-volume/schema/VolumeBounds.hpp"

namespace derivean::world {

struct MaterialPatch {
    Vector3Double centerInFrameMeters;
    double edgeMeters{};
    MaterialFill fill;
    VolumeBounds boundsMeters{};
    std::optional<CarriedCut> cut{};
    MaterialFill other{};
    double occupiedCubicMeters{}; // Clipped support computed at assembly.
};

} // namespace derivean::world
