#pragma once
#include "world-material/schema/MaterialPortion.hpp"

namespace derivean::world {
struct Delivery {
    MaterialPortion portion;
    std::size_t next{};
};
} // namespace derivean::world
