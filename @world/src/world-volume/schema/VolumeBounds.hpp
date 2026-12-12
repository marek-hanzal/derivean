#pragma once

#include <array>

namespace derivean::world {

// Coordinates in base-cell units, including fractional dyadic cuts.
struct VolumeBounds {
    std::array<double, 3> lower{};
    std::array<double, 3> upper{};
};

} // namespace derivean::world
