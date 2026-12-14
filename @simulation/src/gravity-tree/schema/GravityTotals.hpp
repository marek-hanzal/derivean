#pragma once
#include "gravity-interaction/schema/GravityBody.hpp"
#include "gravity-near/schema/RepeatedGeometry.hpp"
#include "gravity-tree/schema/GravityStatistics.hpp"
#include "gravity/schema/GravityMechanics.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include <stop_token>

namespace derivean::simulation::gravity::tree {
using VectorSum = std::array<world::CompensatedSum, 3>;

struct GravityTotals {
    std::span<const GravityBody> bodies;
    GravityMechanics& mechanics;
    GravityStatistics& statistics;
    std::vector<VectorSum> forces;
    std::vector<VectorSum> torques;
    world::CompensatedSum energy{};
    RepeatedGeometry* repeatedGeometry{};
    std::stop_token cancellation{};
};
} // namespace derivean::simulation::gravity::tree
