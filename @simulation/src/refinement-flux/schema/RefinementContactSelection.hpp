#pragma once
#include "material-geometry/schema/SpaceBox.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"

namespace derivean::simulation::transfer {
struct RefinementContactSelection {
    world::MatterView source;
    // Closed crop of the S09d physical contact, independent of the search extent.
    world::SpaceBox region;
};
} // namespace derivean::simulation::transfer
