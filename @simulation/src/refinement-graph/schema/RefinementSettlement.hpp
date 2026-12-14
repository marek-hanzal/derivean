#pragma once
#include "refinement-flux/schema/RefinementFluxPoint.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <vector>

namespace derivean::simulation::refinement {
struct RefinementSettlement {
    world::MatterView source;
    std::vector<transfer::RefinementFluxPoint> replacements;
};
} // namespace derivean::simulation::refinement
