#pragma once
#include "world-advection/schema/Delivery.hpp"
#include <span>

namespace derivean::world {
struct DeliveryList {
    std::span<const Delivery> entries;
    std::size_t first{};
};
} // namespace derivean::world
