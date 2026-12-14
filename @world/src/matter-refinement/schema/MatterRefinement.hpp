#pragma once
#include "matter-refinement/schema/MatterPartitionChange.hpp"
#include "matter-refinement/schema/MatterRefinementWork.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <vector>

namespace derivean::world {
struct MatterRefinement {
    MatterView source;
    MatterView matter;
    // Ascending source owner order. Untouched owners keep their source point numbers.
    std::vector<MatterPartitionChange> changes;
    MatterRefinementWork work;
};
} // namespace derivean::world
