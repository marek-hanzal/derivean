#pragma once
#include "material-geometry/schema/SpaceBox.hpp"

namespace derivean::simulation::refinement {
struct RefinementRegion {
    world::SpaceBox accuracy;
    world::SpaceBox reads;
};
} // namespace derivean::simulation::refinement
