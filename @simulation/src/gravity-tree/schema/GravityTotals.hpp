#pragma once
#include "gravity-interaction/schema/GravityBody.hpp"
#include "gravity-tree/schema/GravityStatistics.hpp"
#include "gravity/schema/GravityMechanics.hpp"
#include "matter/fn/MaterialTotals.hpp"

namespace derivean::simulation::gravity::tree {
using VectorSum = std::array<world::CompensatedSum, 3>;

struct GravityTotals {
    std::span<const GravityBody> bodies;
    GravityMechanics& mechanics;
    GravityStatistics& statistics;
    std::vector<VectorSum> forces;
    std::vector<VectorSum> torques;
    world::CompensatedSum energy{};
};
} // namespace derivean::simulation::gravity::tree
