#pragma once
#include "material-geometry/schema/SpaceBox.hpp"
#include <cstddef>

namespace derivean::world {
struct SpatialLayout {
    SpaceBox coverage;
    double cellWidthMeters;
    std::size_t maximumReferences;
};
} // namespace derivean::world
