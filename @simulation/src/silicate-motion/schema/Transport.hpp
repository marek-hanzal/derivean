#pragma once
#include "silicate-motion/schema/DeliveryBatch.hpp"
#include "silicate-motion/schema/FlowCell.hpp"
#include <vector>

namespace derivean::simulation::motion {
struct Transport {
    std::vector<FlowCell> cells;
    std::vector<DeliveryBatch> batches{1};
};
} // namespace derivean::simulation::motion
