#pragma once

#include "world-lava/constant/LavaMesh.hpp"
#include "world-vector/schema/Vector3Double.hpp"

#include <array>
#include <cstddef>

namespace derivean::world {

// Derived from contiguous contributions in one cell. Retain the order
// of the mass owner, including a cell which intersects only some sectors.
struct LavaStencil {
    Vector3Double vent{};
    std::array<Vector3Double, lavaSectors> bearings{};
    std::size_t bearingCount{};
    std::size_t firstBand{};
    std::size_t bandCount{};
};

} // namespace derivean::world
