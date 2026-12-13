#pragma once
#include "chemistry/schema/ElementMasses.hpp"
#include "silicate-motion/schema/FlowCell.hpp"
#include <vector>

namespace derivean::simulation::motion {
struct Transport {
    std::vector<FlowCell> cells;
    std::vector<chemistry::ElementMasses> fractions;
    std::vector<chemistry::ElementMasses> incomingDifferences;
};
} // namespace derivean::simulation::motion
