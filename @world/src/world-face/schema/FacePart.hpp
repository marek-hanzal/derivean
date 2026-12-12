#pragma once

#include "world-vector/schema/Vector3Double.hpp"
#include "world-volume/schema/VolumeAddress.hpp"

#include <optional>

namespace derivean::world {

// A pair of adjacent leaf addresses identifies one connected overlap.
// Sides 0..5 are the lower and upper faces in each of the three local axes.
struct FacePart {
    unsigned side{};
    std::optional<VolumeAddress> neighbor;
    unsigned neighborSide{};
    double areaSquareMeters{};
    Vector3Double outwardAreaVectorSquareMeters;
};

} // namespace derivean::world
