#pragma once

#include "world-vector/schema/Vector3Double.hpp"

#include <array>
#include <cstdint>

namespace derivean::simulation::planet {

// Four local walls followed by their transverse continuations through the four neighbours.
// At a cube corner two continuations coincide. The unused entry has zero weight.
struct SurfaceStrainStencil {
    world::Vector3Double up;
    world::Vector3Double east;
    world::Vector3Double north;
    std::array<std::uint32_t, 4> neighbors{};
    std::array<world::Vector3Double, 4> gradientPerMeter{};
    std::array<std::uint32_t, 12> edges{};
    std::array<std::array<double, 6>, 12> weightsPerKilogram{};
};

} // namespace derivean::simulation::planet
