#pragma once
#include "material-geometry/schema/ExactPosition.hpp"
#include <bitset>

namespace derivean::world {
struct ExactIntersectionVertex {
    ExactPosition position;
    // At most ten supporting planes: four source faces and six box faces.
    std::bitset<10> planes;
};
} // namespace derivean::world
