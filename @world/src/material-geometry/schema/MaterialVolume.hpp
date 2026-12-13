#pragma once
#include "world-vector/schema/Vector3Double.hpp"
#include <array>

namespace derivean::world {

// One uniform, finite material point. Its four corners own position and extent together.
struct MaterialVolume {
    std::array<Vector3Double, 4> cornersMeters;
};
} // namespace derivean::world
