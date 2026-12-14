#pragma once
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "material-geometry/schema/SpaceBox.hpp"

namespace derivean::simulation::refinement {
[[nodiscard]] inline bool validClosedSpatialRegion(world::SpaceBox region) {
    return world::finitePosition(region.lowerMeters) && world::finitePosition(region.upperMeters) &&
           world::boxesOverlap(region, region, true);
}
} // namespace derivean::simulation::refinement
