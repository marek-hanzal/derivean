#pragma once

#include "world-material/schema/MaterialState.hpp"

#include <cstddef>

namespace derivean::world {

struct MaterialRange {
    std::size_t first{};
    std::size_t count{};
    MaterialState state = MaterialState::Unavailable;
};

} // namespace derivean::world
