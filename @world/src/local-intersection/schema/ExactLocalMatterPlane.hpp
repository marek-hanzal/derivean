#pragma once
#include "material-geometry/fn/ExactVector.hpp"
#include <cstddef>

namespace derivean::world {
struct ExactLocalMatterPlane {
    ExactVector inward;
    Integer offset;
    int coordinateExponent;
    std::size_t dominantAxis;
    int dominantExponent;
    double dominantSignificand;
};
} // namespace derivean::world
