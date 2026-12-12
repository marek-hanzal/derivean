#pragma once

#include "world-vector/schema/Vector3Double.hpp"
#include "world-volume/schema/VolumeAddress.hpp"

#include <cstddef>

namespace derivean::world {

struct MaterialPortion {
    double massKilograms{};
    double enthalpyJoules{};
    Vector3Double momentumKilogramMetersPerSecond{};
    std::size_t composition{};
    std::size_t originEvent{};
    VolumeAddress origin{};
};

} // namespace derivean::world
