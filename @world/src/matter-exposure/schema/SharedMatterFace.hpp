#pragma once
#include "material-geometry/schema/SpaceBox.hpp"
#include <cstddef>

namespace derivean::world {
struct SharedMatterFace {
    std::size_t firstVolume;
    std::size_t firstBoundary;
    std::size_t secondVolume;
    std::size_t secondBoundary;
    SpaceBox bounds;
};
} // namespace derivean::world
