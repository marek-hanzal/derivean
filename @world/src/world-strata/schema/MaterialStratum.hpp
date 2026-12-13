#pragma once

#include "world-volume/schema/VolumeBounds.hpp"
#include <cstddef>

namespace derivean::world {

// The first two bounds are panel tangents. The third is distance from the planet centre in metres.
struct MaterialStratum {
    std::size_t ordinal{};
    VolumeBounds bounds;
};

} // namespace derivean::world
