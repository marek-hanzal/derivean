#pragma once
#include "world-advection/fn/Deliver.hpp"

namespace derivean::simulation::motion {
struct DeliveryBatch {
    std::vector<world::Delivery> deliveries;
    decltype(world::MaterialInventory::massResiduals) massResiduals;
};
} // namespace derivean::simulation::motion
