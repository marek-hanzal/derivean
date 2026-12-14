#pragma once
#include "matter/schema/MaterialPointInput.hpp"
#include "spatial-index/schema/SpatialLayout.hpp"
#include <cstddef>
#include <vector>

namespace derivean::simulation::hydrostatic {
struct HydrostaticGeometry {
    // Pass points and layout together to S01. The mapping is local to this candidate.
    std::vector<world::MaterialPointInput> points;
    std::vector<std::size_t> layerByPoint;
    world::SpatialLayout layout;
    double minimumSurfaceRadiusMeters;
    double maximumSurfaceRadiusMeters;
    double maximumRelativeLayerVolumeError;
};
} // namespace derivean::simulation::hydrostatic
