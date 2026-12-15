#pragma once
#include "gravity/schema/BarnesHutBody.hpp"
#include "gravity/schema/BarnesHutNode.hpp"
#include <vector>

namespace derivean::simulation::gravity {
struct BarnesHutTree {
    std::vector<BarnesHutNode> nodes;
    std::vector<BarnesHutBody> bodies;
};
} // namespace derivean::simulation::gravity
