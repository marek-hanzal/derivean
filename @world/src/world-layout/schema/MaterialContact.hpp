#pragma once

#include "world-vector/schema/Vector3Double.hpp"
#include <cstddef>

namespace derivean::world {

// Indices into shares. Area vector points out of the first region.
struct MaterialContact {
    std::size_t first{};
    std::size_t second{};
    double areaSquareMeters{};
    Vector3Double areaVectorSquareMeters;
    std::size_t firstComponent{};
    std::size_t secondComponent{};
};

} // namespace derivean::world
